"""Backbones for alpha-carbon-only models: coarse-grained structures and their trajectories.

What this does
---------------
The alpha carbons are the input -- a coarse-grained model, a trajectory of one,
a CA-only PDB -- and N, C and O are inferred for every residue from the trace alone. An alpha
carbon stays exactly where it is unless no backbone can be built on it: those are moved first,
by the least that makes one possible (:mod:`dodo.construct.ca_adjust`, and ``adjust_ca`` of
:func:`rebuild_backbone`, which can also be told to move none or to go further), and the
report says how many moved and how far. It does that by handing the existing
backbone pass exactly what it expects. The structure is reduced to one alpha carbon
per residue and each continuous run of residues is marked as a region DODO "rebuilt",
so :func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt` places, refines
and polishes it through the same code path the pipeline uses, unchanged.

A note on segments
------------------
A backbone is a chain of peptide units, so it can only be built along residues that are actually
bonded. Within a chain the trace is cut into **segments** wherever two consecutive residues cannot
be: where their numbering is not consecutive (residues numbered 380 and 393 are not neighbours,
whatever their coordinates say), or where their alpha carbons are too far apart for a virtual bond
-- further than :data:`DEFAULT_BREAK_DISTANCE` in **every** frame considered. For a single
structure that is its one set of coordinates. For a trajectory a bond has to be long in all frames
to count as broken, so a transient stretch or a periodic-boundary jump in a few frames does not
split the chain, while a residue missing from the model does. Both rules can be switched off:
``ignore_numbering=True`` trusts the coordinates alone and ``break_distance=None`` the numbering
alone.

Each segment is handed to the backbone pass as its own polymer. That is deliberate: the pass was
written for regions separated by folded domains, so it may bond any two consecutive "rebuilt"
residues of one chain -- its clash polish forms a peptide unit between them and its seam closure
would aim a carbonyl at the other side of a gap. Separate polymers make both impossible by
construction. The output carries the input's chain ids and residue numbering unchanged. A
segment of one residue has no peptide unit to build and keeps its alpha carbon alone; that is
reported, not hidden.

Ensembles: multi-model files and trajectories
---------------------------------------------
A multi-model PDB or mmCIF is read whole (:mod:`dodo.io.ensemble`): the first model supplies the
atoms and every model supplies coordinates, so a STARLING ensemble, an NMR-style file or DODO's
own multi-model output gets one backbone per model. A GROMACS ``.xtc`` carries coordinates and
nothing else, so it is read against the structure file that supplies the atoms
(:mod:`dodo.io.xtc`); one model is built per frame. Either way segments are decided once for the
whole set, so every model has the same atoms in the same order and the result writes as one
multi-model PDB or mmCIF, or as an XTC with a companion topology.

Frames are independent of one another -- nothing built for one is consulted for the next -- so
they are built in parallel across processes when there is enough work to pay for starting them
(:func:`choose_workers`). The result is bit-identical to building them one after another.

Cis peptides
------------
Two alpha carbons closer than 3.30 A are not a compressed trans peptide: that distance is the
measured boundary between the cis and the trans population
(:data:`dodo.validate.reference.CA_CA_CIS_THRESHOLD`), and in real structures nearly every link
below it is cis, 2.70 to 3.20 A across (:data:`~dodo.construct.backbone_refine.REAL_CIS_CA_CA`).
Such a pair is given a cis peptide unit (omega 0) with exact bond lengths, over the window 2.60
to 3.30 A (:func:`~dodo.construct.backbone_refine.peptide_unit_geometry`). Built as a trans unit,
which is what used to happen, a real cis-proline came out with a C-N bond of 0.92 A. The report
counts the units built cis: a handful before prolines is a protein, hundreds is a trace whose
virtual bonds are simply too short.

What this cannot fix
--------------------
The alpha carbons are taken as given. A model whose virtual bonds are far from the 3.8 A a real
peptide spans -- a diffusion model's raw output, say, measured here at 0.26 to 8.46 A on one such
trajectory -- gets a backbone whose atoms crowd or stretch to match. The report counts those
bonds so the source is not mistaken for the reconstruction.

It also says what was BUILT. A trans peptide unit flexes its two bond angles to span the alpha
carbons it is given, with exact bonds, from 3.687 to 3.924 A
(:func:`~dodo.construct.backbone_refine.trans_flex_range`); beyond that it stops flexing and the
difference lands in the peptide C-N bond, which stays inside the window ``dodo validate`` accepts
from 3.608 to 4.009 A. Real proteins live inside that: MEASURED, 0 of 7,750 peptide bonds outside
the window on 6kn7 reduced to alpha carbons (262 when the unit was rigid and sized for 3.81 A),
and 962 of 2,780 over 20 frames of the diffusion-model trajectory. The report measures every
peptide bond in the models it returns and counts those outside the window
(:func:`peptide_bond_window`), so it and the validator agree about the output.

And it says what the alpha carbons could be at all. A backbone is built across every link of a
segment, so "built" does not mean "a peptide": each link is classed by its spacing alone
(:func:`~dodo.construct.backbone_refine.classify_links`) as the spacing of a real cis peptide
(2.70 to 3.20 A), one a trans peptide spans (3.608 to 4.009 A), or one no peptide spans, and the
report carries the three counts (:attr:`CATraceReport.diagnosis`). The units built cis are
split the same way, real spacing against fallback; residues whose N-CA-C angle the alpha
carbons force out of range are counted; and a trace whose built backbone has the wrong hand --
a mirror image, or a model with none -- is flagged. It is a separate count, and does not decide
:attr:`CATraceReport.ok`: a trace whose every residue received its backbone is a complete
result, and whether its spacing was a peptide's is the input's property, reported beside it.
"""

from __future__ import annotations

import os
import pickle
import shutil
import sys
import tempfile
import time
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from ..constants import (
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_CA_BOND_LENGTH,
    N_CA_BOND_LENGTH,
)
from ..exceptions import (
    BuildError,
    DodoError,
    GeometryError,
    InvalidParameterError,
    StructureFileError,
)
from ..structure import Chain, Domain, DomainKind, Span, Structure
from .backbone_refine import (
    RESIDUE_CLASS_GLY,
    RESIDUE_CLASS_PRO,
    n_ca_c_window,
    residue_classes,
)
from .ca_adjust import (
    ADJUST_OFF,
    ADJUST_REPAIR,
    ADJUST_STRICT,
    CAAdjustment,
    adjust_alpha_carbons,
    check_adjust_level,
)
from .ca_backbone import (
    LeftoverContacts,
    TraceDiagnosis,
    add_backbone_to_rebuilt,
    diagnose_trace,
    leftover_contacts,
)

if TYPE_CHECKING:  # pragma: no cover
    from ..io.xtc import FrameSelection, XTCTrajectory

__all__ = [
    "DEFAULT_BREAK_DISTANCE",
    "PEPTIDE_REACH",
    "SHORTEST_PEPTIDE_CA_CA",
    "CATrace",
    "CATraceReport",
    "TraceSegment",
    "backbone_for_trace",
    "check_output_paths",
    "choose_workers",
    "peptide_bond_window",
    "prepare_ca_trace",
    "rebuild_backbone",
]

#: Longest CA(i)-CA(i+1) separation still treated as a virtual bond, in Angstroms.
#:
#: 1.3 times the ideal, which is the margin the PDB writer uses to decide whether consecutive
#: alpha carbons get a CONECT record (``dodo.io.write._MAX_BONDED_CA_CA_DISTANCE``). Using the
#: same number means a segment this module builds is exactly one the writer draws as connected,
#: and a break it declares is exactly one the writer leaves undrawn.
DEFAULT_BREAK_DISTANCE: float = 1.3 * CA_CA_BOND_LENGTH

#: Longest CA-CA separation a peptide unit with exact bond lengths can span, in Angstroms: the
#: three bonds laid end to end. Beyond it no carbon can sit at once 1.525 A from its own alpha
#: carbon and 1.329 A from a nitrogen that is 1.458 A from the next one, so the placement falls
#: back to the nearest point and a bond comes out long. Real virtual bonds sit near 3.8 A.
PEPTIDE_REACH: float = CA_C_BOND_LENGTH + C_N_PEPTIDE_BOND_LENGTH + N_CA_BOND_LENGTH


def _cis_ca_ca() -> float:
    """CA-CA separation of an ideal *cis* peptide, the shortest a real peptide unit produces.

    Derived from the measured bond lengths and angles rather than quoted: with C at the origin
    and N along +x, CA(i) sits at the CA-C-N angle off the C->N direction, CA(i+1) at the C-N-CA
    angle off the N->C direction, and *cis* puts them on the same side of the bond. The *trans*
    arrangement of the same numbers gives 3.804 A, the figure quoted in
    :mod:`dodo.constants`; this gives 2.77 A.
    """
    ca_i = CA_C_BOND_LENGTH * np.array(
        [np.cos(np.radians(CA_C_N_ANGLE)), np.sin(np.radians(CA_C_N_ANGLE))]
    )
    turn = np.radians(180.0 - C_N_CA_ANGLE)
    ca_next = np.array([C_N_PEPTIDE_BOND_LENGTH, 0.0]) + N_CA_BOND_LENGTH * np.array(
        [np.cos(turn), np.sin(turn)]
    )
    return float(np.linalg.norm(ca_next - ca_i))


#: Separation, in Angstroms, below which two consecutive alpha carbons are one point: there is no
#: direction between them, so no peptide unit can be placed. The figure the backbone pass itself
#: refuses at (``ca_backbone`` and ``backbone_refine`` both test ``< 1e-9``); kept equal so that
#: :func:`prepare_ca_trace` turns away exactly the frames the pass would have died on.
_COINCIDENT_CA_CA: float = 1e-9

#: Shortest CA-CA separation a real peptide unit produces, in Angstroms -- an ideal *cis*
#: peptide. Below it the backbone atoms of consecutive residues have nowhere to go but into each
#: other, so a virtual bond shorter than this is reported as one no backbone can satisfy.
#:
#: "Ideal" here means closed with the bond angles of a TRANS peptide. Real cis peptides open both
#: angles by a few degrees and span 2.97-3.04 A (the eight in this repository's fixtures), and the
#: cis unit built for them flexes to cover 2.60-3.30 A -- so a virtual bond between 2.60 A and
#: this is counted here AND built cis with exact bonds.
SHORTEST_PEPTIDE_CA_CA: float = _cis_ca_ca()


@lru_cache(maxsize=1)
def peptide_bond_window() -> tuple[float, float]:
    """Return the shortest and longest C(i)-N(i+1) distance counted as a sound peptide bond.

    The validator's own window, so that a bond this module reports as bad is exactly one
    ``dodo validate`` reports and a bond it passes is one the validator passes
    (:func:`dodo.validate.bonds.validate_bonds`, at its default tolerances): the peptide bond
    measured over the proteome reference, :data:`~dodo.validate.reference.PEPTIDE_BOND_LENGTH`
    (1.3376 A, sd 0.0086 over 15,065,706 bonds), give or take the larger of
    :data:`~dodo.validate.bonds.DEFAULT_TOLERANCE_SIGMA` standard deviations and
    :data:`~dodo.validate.bonds.DEFAULT_ABSOLUTE_TOLERANCE` -- 0.06 A, so 1.2776 to 1.3976 A.

    For a trans unit that is alpha carbons 3.608 to 4.009 A apart
    (:func:`~dodo.construct.backbone_refine.trans_span_range`; the bond is exact from 3.687 to
    3.924); a cis unit, and an unrefined placement, hold the bond at 1.329 A whatever the
    spacing. So a trace can be entirely buildable -- no virtual bond beyond
    :data:`PEPTIDE_REACH` or below :data:`SHORTEST_PEPTIDE_CA_CA` -- and still have peptide
    bonds outside this, which is why the report carries both counts.
    """
    from ..validate.bonds import DEFAULT_ABSOLUTE_TOLERANCE, DEFAULT_TOLERANCE_SIGMA
    from ..validate.reference import PEPTIDE_BOND_LENGTH, PEPTIDE_BOND_SD

    tolerance = max(DEFAULT_TOLERANCE_SIGMA * PEPTIDE_BOND_SD, DEFAULT_ABSOLUTE_TOLERANCE)
    return PEPTIDE_BOND_LENGTH - tolerance, PEPTIDE_BOND_LENGTH + tolerance


_BASE36 = "0123456789abcdefghijklmnopqrstuvwxyz"


def _short_id(index: int) -> str:
    """Return a chain id of at most four characters for ``index``, the width a Structure stores."""
    if index == 0:
        return "0"
    digits = []
    while index:
        index, remainder = divmod(index, 36)
        digits.append(_BASE36[remainder])
    text = "".join(reversed(digits))
    if len(text) > 4:  # pragma: no cover - 1.68 million chains
        raise GeometryError(f"Too many segments to label: {index}.")
    return text


@dataclass(frozen=True, slots=True)
class TraceSegment:
    """One continuous run of bonded residues within a chain.

    Attributes
    ----------
    chain_id
        The input's chain id.
    start, stop
        Half-open positional residue range in the trace, ``[start, stop)``.
    first_residue, last_residue
        The file's own numbering of the first and last residue, insertion code included.
    """

    chain_id: str
    start: int
    stop: int
    first_residue: str
    last_residue: str

    @property
    def n_residues(self) -> int:
        """Residues in this segment."""
        return self.stop - self.start

    @property
    def built(self) -> bool:
        """Whether a backbone can be placed: a peptide unit needs two alpha carbons."""
        return self.n_residues >= 2

    @property
    def refined(self) -> bool:
        """Whether refinement runs: it needs an N-CA-C angle, so three residues."""
        return self.n_residues >= 3

    def __str__(self) -> str:
        span = (
            self.first_residue
            if self.n_residues == 1
            else f"{self.first_residue}-{self.last_residue}"
        )
        unit = "residue" if self.n_residues == 1 else "residues"
        text = f"chain {self.chain_id}: {span} ({self.n_residues} {unit})"
        if not self.built:
            text += ", alpha carbon only: no neighbour to form a peptide unit with"
        elif not self.refined:
            text += ", placed but not refined: refinement needs three residues"
        return text


@dataclass(slots=True)
class CATrace:
    """A structure reduced to its alpha carbons and cut into segments, ready for a backbone.

    Attributes
    ----------
    reference
        The input reduced to one alpha carbon per residue, with the input's chains. Residues that
        had no alpha carbon are gone; nothing else about the residues has changed.
    segmented
        The same atoms, re-chained one chain per segment and with every segment of two or more
        residues marked as a rebuilt region. This is what the backbone pass consumes; nothing
        outside this module needs it.
    segments
        Every segment, in residue order.
    ca_frames
        ``(n_frames, n_residues, 3)`` alpha-carbon coordinates per trajectory frame, in
        Angstroms, or ``None`` when the structure's own coordinates are the only frame.
    input_atom_indices
        ``(n_residues,)`` index into the *input* structure's atoms of each kept alpha carbon.
    n_dropped_atoms
        Atoms of the input that were not alpha carbons and were discarded.
    dropped_residues
        Labels of input residues that had no alpha carbon and so are not in the trace.
    notes
        What was inferred or discarded along the way, in words.
    """

    reference: Structure
    segmented: Structure
    segments: tuple[TraceSegment, ...]
    ca_frames: np.ndarray | None
    input_atom_indices: np.ndarray
    n_dropped_atoms: int
    dropped_residues: tuple[str, ...]
    notes: list[str] = field(default_factory=list)

    @property
    def n_residues(self) -> int:
        """Residues in the trace."""
        return self.reference.n_residues

    @property
    def n_frames(self) -> int:
        """Frames to build: the trajectory's, or one for the structure itself."""
        return 1 if self.ca_frames is None else int(self.ca_frames.shape[0])

    @property
    def bonded_to_next(self) -> np.ndarray:
        """Whether each residue is bonded to the one after it: ``(n_residues - 1,)`` booleans.

        True exactly between consecutive residues of one segment -- the pairs a peptide unit is
        built across, in every frame. This is what the writers are given as the connectivity
        (:func:`~dodo.io.write_structure`'s ``bonded_to_next``), so that a written file records
        the bonds that were built rather than the ones a distance test finds in one frame.
        """
        bonded = np.zeros(max(self.n_residues - 1, 0), dtype=bool)
        for segment in self.segments:
            bonded[segment.start : segment.stop - 1] = True
        return bonded

    def ca_xyz(self, frame: int = 0) -> np.ndarray:
        """Alpha-carbon coordinates of one frame, ``(n_residues, 3)``."""
        if self.ca_frames is None:
            if frame != 0:
                raise InvalidParameterError(
                    f"This trace has no trajectory, so frame {frame} does not exist."
                )
            coords: np.ndarray = self.reference.xyz
            return coords
        if not 0 <= frame < self.n_frames:
            raise InvalidParameterError(
                f"Frame {frame} is out of range for {self.n_frames} frame(s)."
            )
        selected: np.ndarray = self.ca_frames[frame]
        return selected


def _check_break_distance(break_distance: object) -> None:
    """Refuse a ``break_distance`` that is not a positive number or ``None``, saying what it is for.

    The check used to hand whatever it was given to ``np.isfinite``, so text -- ``"4"``, straight
    from a configuration file -- died on numpy's ``ufunc 'isfinite' not supported for the input
    types``, which names neither the argument nor what it should have been.
    """
    if break_distance is None:
        return
    positive = False
    if isinstance(break_distance, (int, float, np.integer, np.floating)) and not isinstance(
        break_distance, (bool, np.bool_)
    ):
        value = float(break_distance)
        positive = bool(np.isfinite(value)) and value > 0.0
    if not positive:
        raise InvalidParameterError(
            f"break_distance must be a positive number or None, got {break_distance!r}. It is "
            f"the longest distance, in Angstroms, between consecutive alpha carbons that still "
            f"counts as a bond: a chain is cut where they are further apart than that in every "
            f"frame. The default is {DEFAULT_BREAK_DISTANCE:.3f}; None never cuts on distance."
        )


def _contiguous_numbering(structure: Structure) -> np.ndarray:
    """Whether residue ``i+1`` follows residue ``i`` in the file's numbering, ``(n-1,)``.

    The validator's rule (:func:`dodo.validate.bonds._consecutive_pairs`): a step of one, or the
    same number with a different insertion code. Kept identical so a break declared here is a
    break the validator agrees with, and never a bond it goes on to check.
    """
    delta = structure.residue_number[1:] - structure.residue_number[:-1]
    different_icode = structure.insertion_code[1:] != structure.insertion_code[:-1]
    contiguous: np.ndarray = (delta == 1) | ((delta == 0) & different_icode)
    return contiguous


def prepare_ca_trace(
    structure: Structure,
    *,
    frames: np.ndarray | None = None,
    break_distance: float | None = DEFAULT_BREAK_DISTANCE,
    ignore_numbering: bool = False,
    frame_labels: Sequence[str] | None = None,
) -> CATrace:
    """Reduce a structure to its alpha carbons and cut each chain into bonded segments.

    Parameters
    ----------
    structure
        Any structure. Atoms other than alpha carbons are discarded and counted; residues with no
        alpha carbon at all (capping groups, ligands) are dropped and named in the notes.
    frames
        Trajectory coordinates in Angstroms, ``(n_frames, n_atoms, 3)``, where ``n_atoms`` is
        either the input structure's atom count (the frames are then indexed down to its alpha
        carbons) or the number of residues that have one (the frames are already alpha carbons,
        in residue order). Anything else is rejected with both counts.
    break_distance
        Consecutive alpha carbons further apart than this in every frame are not bonded, so the
        chain is cut between them. ``None`` never cuts on distance.
    ignore_numbering
        Do not cut where consecutive residues are not numbered consecutively.
    frame_labels
        What to call each frame in an error, one per frame of ``frames`` -- ``"frame 217 of
        run.xtc"``, ``"model 3 of nmr.pdb"`` -- so that a frame is named the way whoever chose
        the frames numbers them. Default ``"frame 0"``, ``"frame 1"``, ..., by position in
        ``frames``.

    Returns
    -------
    CATrace

    Raises
    ------
    ~dodo.exceptions.BuildError
        If no residue has an alpha carbon.
    ~dodo.exceptions.GeometryError
        If a coordinate is not finite, or if two bonded alpha carbons are at the same position
        in some frame: no peptide unit can be placed on a virtual bond of no length, and the
        build would stop at that frame however many it had finished. The message names the
        frame and the residues. Checked here, over every frame at once, before anything is
        built.
    ~dodo.exceptions.StructureFileError
        If ``frames`` has an atom count that matches neither the structure nor its alpha
        carbons.
    ~dodo.exceptions.InvalidParameterError
        If ``break_distance`` is not a positive number.
    """
    _check_break_distance(break_distance)
    notes: list[str] = []

    # Which residues have an alpha carbon, and which atom it is. Computed by hand rather than
    # through Structure.ca_indices, which raises on the first residue without one -- here that
    # residue is dropped and named instead. Last CA wins for a residue carrying several, which
    # is the choice ca_indices makes for the same residue once it survives.
    is_ca = structure.atom_name == "CA"
    ca_of_residue = np.full(structure.n_residues, -1, dtype=np.int64)
    ca_of_residue[structure.residue_index[is_ca]] = np.flatnonzero(is_ca)
    has_ca = ca_of_residue >= 0
    if not has_ca.any():
        raise BuildError(
            f"No residue of {structure.source or 'this structure'} has an alpha carbon, so there "
            f"is no trace to build a backbone on."
        )
    dropped_residues = tuple(structure.residue_label(int(i)) for i in np.flatnonzero(~has_ca))
    if dropped_residues:
        shown = ", ".join(dropped_residues[:5])
        more = f" and {len(dropped_residues) - 5} more" if len(dropped_residues) > 5 else ""
        notes.append(
            f"{len(dropped_residues)} residue(s) have no alpha carbon and are not part of the "
            f"trace: {shown}{more}."
        )
    per_residue = np.bincount(structure.residue_index[is_ca], minlength=structure.n_residues)
    crowded = np.flatnonzero(per_residue > 1)
    if crowded.size:
        notes.append(
            f"{crowded.size} residue(s) carry more than one alpha carbon (the first is "
            f"{structure.residue_label(int(crowded[0]))}); the one Structure.ca_indices resolves "
            f"to was kept. This usually means unresolved alternate conformers."
        )
    input_atom_indices = ca_of_residue[has_ca]

    kept = structure if bool(has_ca.all()) else structure.select_residues(has_ca)
    ca_mask = np.zeros(kept.n_atoms, dtype=bool)
    ca_mask[kept.ca_indices] = True
    reference = kept.select_atoms(ca_mask) if not ca_mask.all() else kept.copy()
    # Every input atom that is not a kept alpha carbon -- side chains, backbone atoms, hydrogens,
    # and the atoms of residues dropped above for having no alpha carbon at all.
    n_dropped_atoms = int(structure.n_atoms - reference.n_atoms)
    if n_dropped_atoms:
        notes.append(
            f"{n_dropped_atoms} atom(s) other than the kept alpha carbons were discarded; only the "
            f"alpha carbons are used and only they are kept in the output."
        )
    # The input's own region assignment, if it carried one, has no meaning for a trace that is
    # about to be re-segmented; the reference is the input reduced to alpha carbons and no more.
    for chain in reference.chains:
        chain.domains = []
    n_res = reference.n_residues
    bad = np.flatnonzero(~np.all(np.isfinite(reference.xyz), axis=1))
    if bad.size:
        raise GeometryError(
            f"{bad.size} alpha carbon(s) have a non-finite coordinate, the first at "
            f"{reference.residue_label(int(bad[0]))}."
        )

    ca_frames: np.ndarray | None = None
    if frames is not None:
        stacked = np.asarray(frames, dtype=np.float64)
        if stacked.ndim == 2:
            stacked = stacked[None]
        if stacked.ndim != 3 or stacked.shape[2] != 3:
            raise GeometryError(
                f"frames must be shaped (n_frames, n_atoms, 3), got {stacked.shape}."
            )
        if stacked.shape[1] == structure.n_atoms:
            ca_frames = np.ascontiguousarray(stacked[:, input_atom_indices, :])
        elif stacked.shape[1] == n_res:
            ca_frames = np.ascontiguousarray(stacked)
            if structure.n_atoms != n_res:
                notes.append(
                    f"The trajectory holds {n_res} atoms per frame where the structure has "
                    f"{structure.n_atoms}, so its atoms were taken as the alpha carbons, one per "
                    f"residue in residue order."
                )
        else:
            # Which way it is off says what probably happened, so say that rather than one
            # piece of advice for every case. (The old text advised reducing the trajectory to
            # the polymer's atoms even when the trajectory was the smaller of the two, and said
            # hydrogens are kept "only when asked" although this path always keeps them.)
            n_given = int(stacked.shape[1])
            if n_given > structure.n_atoms:
                likely = (
                    "A trajectory with more atoms than the structure was written over atoms "
                    "the structure does not hold -- solvent, ions or ligands, which DODO's "
                    "structure reader drops, or atoms the file never had: give the structure "
                    "file the trajectory was written from, or reduce the trajectory to the "
                    "structure's atoms."
                )
            elif n_given < n_res:
                likely = (
                    "A trajectory with fewer atoms than the structure has residues was written "
                    "for another system, or part of this one: give the structure file the "
                    "trajectory was written from."
                )
            else:
                likely = (
                    "A trajectory of some other selection of atoms -- the backbone, the heavy "
                    "atoms -- cannot be matched to the structure: give the structure file the "
                    "trajectory was written from, or a trajectory of the alpha carbons."
                )
            raise StructureFileError(
                f"The trajectory has {n_given} atoms per frame, but the structure has "
                f"{structure.n_atoms} atoms and {n_res} alpha carbons; it matches neither, and "
                f"it has to be one or the other in the same order: every atom of the "
                f"structure, or its alpha carbons alone. {likely}"
            )
        if not np.all(np.isfinite(ca_frames)):
            raise GeometryError("The trajectory contains a non-finite coordinate.")
    coords = reference.xyz[None] if ca_frames is None else ca_frames

    # SEGMENTATION. Residue i+1 is bonded to residue i when both are in one chain, the numbering
    # says they are neighbours, and their alpha carbons are close enough in at least one frame.
    same_chain = reference.chain_index[1:] == reference.chain_index[:-1]
    bonded = same_chain.copy()
    n_numbering_breaks = 0
    if not ignore_numbering and n_res > 1:
        contiguous = _contiguous_numbering(reference)
        n_numbering_breaks = int(np.count_nonzero(same_chain & ~contiguous))
        bonded &= contiguous
    n_distance_breaks = 0
    # Every virtual bond of every frame, measured once: the distance rule just below and the
    # refusal of coincident alpha carbons further down both read it.
    separation = np.linalg.norm(np.diff(coords, axis=1), axis=2)
    if break_distance is not None and n_res > 1:
        far_in_every_frame = separation.min(axis=0) > float(break_distance)
        n_distance_breaks = int(np.count_nonzero(bonded & far_in_every_frame))
        bonded &= ~far_in_every_frame
    if n_res > 1:
        # The backbone pass regroups atoms into residues by (chain, number, insertion code), so two
        # bonded residues sharing one identifier would be merged into one and the pass would then
        # refuse the result. With the numbering rule on they can never be bonded (a zero step with
        # the same code is a break); with it off, the file's numbering is the problem, say so.
        same_key = (reference.residue_number[1:] == reference.residue_number[:-1]) & (
            reference.insertion_code[1:] == reference.insertion_code[:-1]
        )
        colliding = np.flatnonzero(bonded & same_key)
        if colliding.size:
            first = int(colliding[0])
            raise StructureFileError(
                f"Residues {reference.residue_label(first)} and "
                f"{reference.residue_label(first + 1)} are consecutive and share one residue "
                f"identifier, so they cannot be bonded into one segment: the backbone pass tells "
                f"residues apart by their identifiers. Renumber the file, or keep the numbering "
                f"rule (ignore_numbering=False) so they stay separate."
            )
    if frame_labels is not None and len(frame_labels) != coords.shape[0]:
        raise InvalidParameterError(
            f"frame_labels must name each frame: got {len(frame_labels)} for {coords.shape[0]} "
            f"frame(s)."
        )
    _refuse_coincident_alpha_carbons(
        reference, separation, bonded, labels=None if ca_frames is None else (frame_labels or ())
    )
    if n_numbering_breaks:
        notes.append(
            f"{n_numbering_breaks} chain break(s) where consecutive residues are not numbered "
            f"consecutively; pass ignore_numbering=True to bond across them anyway."
        )
    if n_distance_breaks:
        every = " in every frame" if ca_frames is not None and ca_frames.shape[0] > 1 else ""
        notes.append(
            f"{n_distance_breaks} chain break(s) where consecutive alpha carbons are more than "
            f"{float(break_distance or 0.0):.2f} A apart{every}; the validator will report these "
            f"as broken bonds if the residues are numbered consecutively, which is correct."
        )

    starts = [0, *(int(i) + 1 for i in np.flatnonzero(~bonded))]
    stops = [*starts[1:], n_res]
    segments = tuple(
        TraceSegment(
            chain_id=reference.chains[int(reference.chain_index[start])].chain_id,
            start=start,
            stop=stop,
            first_residue=reference.residue_id(start),
            last_residue=reference.residue_id(stop - 1),
        )
        for start, stop in zip(starts, stops, strict=True)
    )

    # The structure the backbone pass sees: one chain per segment, so that nothing in the pass
    # can bond across a break, and one rebuilt IDR domain per buildable segment so that
    # Domain.generated_spans hands the pass exactly the runs to place a backbone on. Assembled
    # by POSITION from the reference's arrays (one atom per residue makes the residue arrays
    # per-atom arrays too) rather than by re-grouping atom records on their identifiers, so a
    # residue is a residue whatever it is called -- two adjacent residues left sharing an
    # identifier after a CA-less one between them was dropped stay two residues.
    segment_of_residue = np.repeat(
        np.arange(len(segments), dtype=np.int64), [s.n_residues for s in segments]
    )
    segmented = Structure(
        xyz=reference.xyz.copy(),
        atom_name=reference.atom_name.copy(),
        element=reference.element.copy(),
        residue_index=np.arange(n_res, dtype=np.int64),
        residue_name=reference.residue_name.copy(),
        residue_number=reference.residue_number.copy(),
        insertion_code=reference.insertion_code.copy(),
        b_factor=reference.b_factor.copy(),
        occupancy=reference.occupancy.copy(),
        chain_index=segment_of_residue,
        residue_atom_offsets=np.arange(n_res + 1, dtype=np.int64),
        inserted=reference.inserted.copy(),
        source=reference.source,
        experimental_method=reference.experimental_method,
        notes=list(reference.notes),
    )
    for index, segment in enumerate(segments):
        chain = Chain(
            structure=segmented, span=Span(segment.start, segment.stop), chain_id=_short_id(index)
        )
        chain.domains = [
            Domain(
                structure=segmented,
                span=Span(segment.start, segment.stop),
                kind=DomainKind.IDR,
                rebuilt=segment.built,
                placed=True,
            )
        ]
        chain.validate_domains()
        segmented.chains.append(chain)
    segmented.validate()

    single = [s for s in segments if not s.built]
    if single:
        notes.append(
            f"{len(single)} residue(s) stand alone with no bonded neighbour and keep their alpha "
            f"carbon only: {', '.join(f'{s.chain_id}:{s.first_residue}' for s in single[:5])}"
            f"{' and more' if len(single) > 5 else ''}."
        )
    return CATrace(
        reference=reference,
        segmented=segmented,
        segments=segments,
        ca_frames=ca_frames,
        input_atom_indices=input_atom_indices,
        n_dropped_atoms=n_dropped_atoms,
        dropped_residues=dropped_residues,
        notes=notes,
    )


def _refuse_coincident_alpha_carbons(
    reference: Structure,
    separation: np.ndarray,
    bonded: np.ndarray,
    *,
    labels: Sequence[str] | None,
) -> None:
    """Raise if two bonded alpha carbons share a position in any frame, naming frame and residues.

    ``separation`` is ``(n_frames, n_residues - 1)`` and ``bonded`` ``(n_residues - 1,)``: only a
    pair a peptide unit will be built across matters. ``labels`` names the frames, a frame it
    does not reach being ``"frame i"``; ``None`` means the structure's own coordinates are the
    only frame, and no frame is named.

    WHY HERE. The backbone pass refuses such a pair too, but only when it reaches the frame, and
    without saying which frame or which residues. MEASURED: frame 217 of 300 was refused after
    7 s of building the 217 before it, by a message that named nothing, and every frame built
    was lost with it. Looking takes one comparison over an array already in hand.
    """
    coincident = (separation < _COINCIDENT_CA_CA) & bonded[None, :]
    if not coincident.any():
        return
    frames_hit = np.flatnonzero(coincident.any(axis=1))
    frame = int(frames_hit[0])
    pairs = np.flatnonzero(coincident[frame])
    first = int(pairs[0])
    pair = f"{reference.residue_label(first)} and {reference.residue_label(first + 1)}"
    others = f" ({pairs.size} such pairs)" if pairs.size > 1 else ""
    unbuildable = (
        "No peptide unit can be placed on a virtual bond of no length, so nothing was built"
    )
    if labels is None:
        raise GeometryError(
            f"The alpha carbons of {pair} are at the same position{others}. {unbuildable}."
        )

    def name(index: int) -> str:
        return labels[index] if index < len(labels) else f"frame {index}"

    also = ""
    if frames_hit.size > 1:
        listed = ", ".join(name(int(i)) for i in frames_hit[1:5])
        more = f" and {frames_hit.size - 5} more" if frames_hit.size > 5 else ""
        also = f" The same is true of {listed}{more}."
    here = name(frame)
    raise GeometryError(
        f"{here[:1].upper()}{here[1:]}: the alpha carbons of {pair} are at the same "
        f"position{others}. {unbuildable}.{also} Leave such frames out with frames= (--frames "
        f"on the command line), or correct their coordinates."
    )


def backbone_for_trace(
    trace: CATrace,
    *,
    frame: int = 0,
    refine: bool = True,
    adjust_ca: str = ADJUST_REPAIR,
    on_region_done: Callable[[int], None] | None = None,
) -> Structure:
    """Place N, C and O on every buildable segment of one frame of a trace.

    Parameters
    ----------
    trace
        From :func:`prepare_ca_trace`.
    frame
        Which frame's alpha carbons to build on. ``0`` for a trace without a trajectory.
    refine
        Run the angle, dihedral and clash refinement after placement, as the pipeline does.
    adjust_ca
        Whether alpha carbons no backbone can be built on are moved first, and how far that
        goes: ``"repair"`` (the default), ``"strict"`` or ``"off"``. See
        :func:`rebuild_backbone`, which also reports what moved; this returns the model alone.
    on_region_done
        Called with each segment's residue count as its backbone is finished, for progress.

    Returns
    -------
    Structure
        A new structure with the input's chains, residue numbering and alpha carbons -- moved
        where ``adjust_ca`` had to move them -- plus N, C
        and O on every residue of a segment of two or more. Every segment of two or more is a
        rebuilt IDR :class:`~dodo.structure.Domain` on its chain, so the validator attributes the
        new atoms to DODO and the writer's region annotation knows what was built.

    Raises
    ------
    ~dodo.exceptions.BuildError
        If no segment has two residues, so nothing at all could be placed.
    """
    coordinates = trace.ca_xyz(frame) if (trace.ca_frames is not None or frame != 0) else None
    return _build_frame(
        trace,
        coordinates,
        refine=refine,
        adjust_ca=check_adjust_level(adjust_ca),
        on_region_done=on_region_done,
    )


@dataclass(frozen=True, slots=True)
class _FrameOutcome:
    """What building one frame produced besides its structure, small enough to cross a pipe.

    Everything here is MEASURED on the frame as built -- the peptide bonds from the coordinates
    in the returned model, the refinement facts from what refinement reported -- so the report
    that sums these over frames describes the models it holds, and a frame built in a worker
    process reports on that worker, not on the parent.

    Attributes
    ----------
    n_bonds, n_short, n_long
        Peptide bonds built (consecutive residues of one segment), and how many fall below and
        above :func:`peptide_bond_window`.
    shortest, longest
        The shortest and longest of them, in Angstroms; NaN when there are none.
    n_cis
        Peptide units built cis.
    n_refined, n_unconverged
        Segments refinement ran on, and how many stopped at the sweep limit.
    n_import_fallbacks, import_reason
        Segments refined on the numpy path because the compiled kernel could not be imported, and
        the reason as the refinement gave it.
    n_cap_fallbacks, cap_example
        Segments refined on the numpy path because they overflowed the kernel's neighbour tables,
        and the first of them as ``(start, stop, reason)``.
    diagnosis
        What the frame's alpha carbons offered and what was built on them, as counts
        (:func:`~dodo.construct.ca_backbone.diagnose_trace` over the built segments).
    contacts
        The contacts the frame was finished with: what ``dodo validate`` will report on the
        returned model between atoms of residues given a backbone
        (:func:`~dodo.construct.ca_backbone.leftover_contacts`).
    adjustment
        What moving this frame's alpha carbons came to, before anything was built on them
        (:func:`~dodo.construct.ca_adjust.adjust_alpha_carbons`).
    """

    n_bonds: int
    n_short: int
    n_long: int
    shortest: float
    longest: float
    n_cis: int
    n_refined: int
    n_unconverged: int
    n_import_fallbacks: int
    import_reason: str | None
    n_cap_fallbacks: int
    cap_example: tuple[int, int, str] | None
    diagnosis: TraceDiagnosis = field(default_factory=TraceDiagnosis)
    contacts: LeftoverContacts = field(default_factory=LeftoverContacts)
    adjustment: CAAdjustment = field(default_factory=CAAdjustment)


def _build_frame(
    trace: CATrace,
    coordinates: np.ndarray | None,
    *,
    refine: bool,
    adjust_ca: str = ADJUST_REPAIR,
    on_region_done: Callable[[int], None] | None = None,
) -> Structure:
    """Build one frame from alpha-carbon coordinates already in hand.

    Everything :func:`backbone_for_trace` does once the frame's coordinates are chosen.
    ``coordinates`` is ``None`` to build on the trace's own.
    """
    return _build_frame_outcome(
        trace, coordinates, refine=refine, adjust_ca=adjust_ca, on_region_done=on_region_done
    )[0]


def _build_frame_outcome(
    trace: CATrace,
    coordinates: np.ndarray | None,
    *,
    refine: bool,
    adjust_ca: str = ADJUST_REPAIR,
    on_region_done: Callable[[int], None] | None = None,
) -> tuple[Structure, _FrameOutcome]:
    """Build one frame and measure it: the unit of work a worker process performs."""
    from .backbone_refine import KERNEL_IMPORT_FALLBACK, peptide_unit_geometry

    prepared = trace.segmented.copy()
    if coordinates is not None:
        prepared.xyz[:] = coordinates
    # THE ALPHA CARBONS, before anything is built on them. Those no backbone can be built on
    # are moved, by the least that will do, and a trace with none comes back as the array it
    # went in as -- so a sound input reaches the backbone pass bit for bit as it was given.
    classes = residue_classes(prepared.residue_name)
    adjusted, adjustment = adjust_alpha_carbons(
        prepared.xyz,
        trace.bonded_to_next,
        level=adjust_ca,
        prolines=classes == RESIDUE_CLASS_PRO,
        glycines=classes == RESIDUE_CLASS_GLY,
    )
    if adjusted is not prepared.xyz:
        prepared.xyz[:] = adjusted

    # The pass is told not to count the contacts it leaves: it sees one chain per segment, and
    # which residues share a chain is part of what the validator calls bonded. They are counted
    # below, on the model as it will be written.
    result = add_backbone_to_rebuilt(
        prepared, refine=refine, on_region_done=on_region_done, contacts=False
    )
    if result.structure is prepared:
        # The pass returns its input untouched when nothing is generated -- here, when every
        # residue stands alone. Writing that back out would be writing the input back out.
        raise BuildError(
            f"No segment of {trace.reference.source or 'this trace'} has two bonded residues, so "
            f"no peptide unit could be placed. If the file's numbering is not meaningful, pass "
            f"ignore_numbering=True; if the alpha carbons are legitimately far apart, raise "
            f"break_distance."
        )
    built = result.structure

    # Re-key the chains to the input's. The pass saw one chain per segment; the output must have
    # the chains the input had, in the same partition (the reference's own chain_index and Chain
    # spans, so a PDB holding two separate runs of one chain id keeps two chains). Residues map
    # one-to-one by position: the pass adds atoms to residues and never changes their number.
    reference = trace.reference
    if built.n_residues != reference.n_residues:
        raise GeometryError(
            f"Placing a backbone changed the residue count from {reference.n_residues} to "
            f"{built.n_residues}, which it must never do."
        )
    final = Structure(
        xyz=built.xyz.copy(),
        atom_name=built.atom_name.copy(),
        element=built.element.copy(),
        residue_index=built.residue_index.copy(),
        residue_name=reference.residue_name.copy(),
        residue_number=reference.residue_number.copy(),
        insertion_code=reference.insertion_code.copy(),
        b_factor=reference.b_factor.copy(),
        occupancy=reference.occupancy.copy(),
        chain_index=reference.chain_index.copy(),
        residue_atom_offsets=built.residue_atom_offsets.copy(),
        inserted=reference.inserted.copy(),
        source=built.source,
        experimental_method=reference.experimental_method,
        notes=list(reference.notes),
    )
    for source_chain in reference.chains:
        final.chains.append(
            Chain(
                structure=final,
                span=source_chain.span,
                chain_id=source_chain.chain_id,
                uniprot_id=source_chain.uniprot_id,
                full_sequence=source_chain.full_sequence,
            )
        )
    for segment in trace.segments:
        chain = final.chains[int(final.chain_index[segment.start])]
        chain.domains.append(
            Domain(
                structure=final,
                span=Span(segment.start, segment.stop),
                kind=DomainKind.IDR,
                rebuilt=segment.built,
                placed=True,
            )
        )
    for chain in final.chains:
        chain.validate_domains()
    final.validate()

    # THE PEPTIDE BONDS, as built. Measured on `final` -- the structure being returned -- between
    # consecutive residues of one segment, which are exactly the pairs a peptide was built across.
    low, high = peptide_bond_window()
    pairs = (
        np.concatenate(
            [np.arange(s.start, s.stop - 1, dtype=np.int64) for s in trace.segments if s.built]
        )
        if any(s.built for s in trace.segments)
        else np.zeros(0, dtype=np.int64)
    )
    atom_of = np.full((2, final.n_residues), -1, dtype=np.int64)
    for row, name in enumerate(("C", "N")):
        named = np.flatnonzero(final.atom_name == name)
        atom_of[row, final.residue_index[named]] = named
    carbon = atom_of[0, pairs]
    nitrogen = atom_of[1, pairs + 1]
    measured = (carbon >= 0) & (nitrogen >= 0)
    bonds = np.linalg.norm(final.xyz[carbon[measured]] - final.xyz[nitrogen[measured]], axis=1)
    ca = final.ca_xyz
    _, is_cis = peptide_unit_geometry(np.linalg.norm(ca[pairs + 1] - ca[pairs], axis=1))

    import_fallbacks = [
        r
        for r in result.fallbacks
        if r.fallback_reason is not None and r.fallback_reason.startswith(KERNEL_IMPORT_FALLBACK)
    ]
    cap_fallbacks = [r for r in result.fallbacks if r not in import_fallbacks]
    outcome = _FrameOutcome(
        n_bonds=int(bonds.size),
        n_short=int(np.count_nonzero(bonds < low)),
        n_long=int(np.count_nonzero(bonds > high)),
        shortest=float(bonds.min()) if bonds.size else float("nan"),
        longest=float(bonds.max()) if bonds.size else float("nan"),
        n_cis=int(np.count_nonzero(is_cis)),
        n_refined=len(result.refinements),
        n_unconverged=len(result.unconverged),
        n_import_fallbacks=len(import_fallbacks),
        import_reason=import_fallbacks[0].fallback_reason if import_fallbacks else None,
        n_cap_fallbacks=len(cap_fallbacks),
        cap_example=(
            (cap_fallbacks[0].start, cap_fallbacks[0].stop, str(cap_fallbacks[0].fallback_reason))
            if cap_fallbacks
            else None
        ),
        diagnosis=diagnose_trace(final, [(s.start, s.stop) for s in trace.segments if s.built]),
        # A residue of a trace arrives as one atom, so one that holds more was built on.
        contacts=leftover_contacts(final, np.diff(final.residue_atom_offsets) > 1),
        adjustment=adjustment,
    )
    return final, outcome


# ---------------------------------------------------------------------------
# Building many frames
# ---------------------------------------------------------------------------

#: Share of virtual bonds no peptide spans above which the summary says so in a line of its
#: own. MEASURED: 0% on 6kn7 and on 100 simulation frames reduced to alpha carbons; 6%, 10% and
#: 22% on three AlphaFold models, all of it in their low-confidence tails; 77% on a diffusion
#: model's raw 20-frame trajectory, and 0% on the same ensemble with its virtual bonds set to
#: 3.81 A.
UNSPANNED_WORTH_SAYING: float = 0.10

#: Serial work, in seconds, above which frames are handed to a pool: at least twice what
#: starting one costs, so that a machine on which starting is twice as slow as here still loses
#: nothing by it. MEASURED on the development machine, from the call to the last of 36 trivial
#: frames coming back (so including each worker's import of numba and its first use of the
#: kernel): 0.51 s for a pool of 2, 0.55 s for 4, 0.63 s for 8, 0.82 s for 18.
_PARALLEL_WORTH_SECONDS: float = 2.0

#: Residues of the first frame built, and thrown away, to learn what a residue of THIS trace
#: costs before deciding whether the job is worth a pool (:func:`_seconds_per_residue`). Enough
#: for the clash polish to have neighbours to look at; few enough to cost milliseconds.
_PROBE_RESIDUES: int = 256

#: The probe is never more than one part in this many of the residues the whole job builds, so
#: that what it costs is a few percent of a small job and nothing measurable of a large one.
_PROBE_SHARE: int = 32

#: The trace a worker process builds on, installed once per worker rather than shipped with
#: every frame.
_WORKER_TRACE: CATrace | None = None

#: How a process started for a build's pool is told apart from every other: its name begins
#: with this. See :func:`_leave_if_rerun_in_a_starting_worker`.
_WORKER_NAME_PREFIX: str = "dodo-backbone-worker"

#: Exit status of a worker that found itself running the script that started it over again.
#: Not a status Python or a shell gives of its own accord (1 and 2 are an error and a usage
#: error, 126 and up are the shell's), so a parent that reads it knows what happened.
_RERUN_EXIT_STATUS: int = 97

#: Names inside the directory a pool's workers are handed (:func:`_trace_handoff`): the pickled
#: trace, and the prefix of the empty file each worker leaves once it has loaded it.
_HANDOFF_TRACE: str = "trace.pickle"
_HANDOFF_STARTED: str = "started-"


def choose_workers(
    workers: int | None,
    *,
    n_frames: int,
    n_residues: int | None = None,
    seconds_per_frame: float | None = None,
    seconds_per_residue: float | None = None,
) -> int:
    """Decide how many processes build ``n_frames`` frames.

    An explicit ``workers`` is honoured, capped at the number of frames; ``1`` means build in
    this process. ``None`` decides from what the caller has MEASURED on the trace in hand, and
    from nothing else; a pool is worth starting when the work it would take over comes to more
    than :data:`_PARALLEL_WORTH_SECONDS`, at least twice what starting one costs.

    * With ``n_residues`` (the residues built per frame) and ``seconds_per_residue`` (what one
      costs, measured on a piece of the first frame: :func:`_seconds_per_residue`), every frame
      is costed at that rate. If the whole job passes the threshold the answer is one process
      per CPU or per frame, whichever is fewer, for all the frames, and no frame is built here
      first -- which for eight frames of a 7,781-residue assembly would be an eighth of the job
      done serially while eighteen CPUs waited.
    * With ``seconds_per_frame`` -- the caller built the first frame here and timed it -- the
      remaining frames go to a pool when their cost at that rate would pass the threshold, and
      are built here if not.

    With no measurement the answer is serial. There used to be a constant in place of the
    measured rate, "the cheapest a frame has been measured to cost" at 0.35 ms per residue; the
    backbone pass then got faster, to 0.08-0.23 ms, the constant stayed, and jobs of half a
    second were handed to eighteen processes that take 0.8 s to start (MEASURED: 100 frames
    of 60 residues, 0.56 s built here, 0.99 s in the pool). A rate that is measured cannot go
    stale. Measuring also matters within one version: on the compiled path the same 140-residue
    chain costs anything from 14 to 79 ms a frame across 20 frames of a diffusion model's raw
    output, because the clash polish has more or less to untangle, and no formula in residues
    sees that.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If ``workers`` is not a whole number of at least 1.
    """
    if workers is not None:
        whole = isinstance(workers, (int, np.integer)) and not isinstance(workers, (bool, np.bool_))
        if not whole or workers < 1:
            raise InvalidParameterError(
                f"workers must be a whole number of at least 1, or None, got {workers!r}. It is "
                f"how many processes build the frames: 1 builds them all in this process, and "
                f"None lets DODO decide from how long a frame takes."
            )
        return max(1, min(int(workers), n_frames))
    cpus = os.cpu_count() or 1
    if n_frames < 2 or cpus < 2:
        return 1
    if seconds_per_frame is None:
        if n_residues is None or seconds_per_residue is None:
            return 1
        whole_job = seconds_per_residue * n_residues * n_frames
        return min(cpus, n_frames) if whole_job >= _PARALLEL_WORTH_SECONDS else 1
    remaining = n_frames - 1
    if seconds_per_frame * remaining < _PARALLEL_WORTH_SECONDS:
        return 1
    return min(cpus, remaining)


def _worker_initialize(trace: CATrace) -> None:
    """Install the trace in a worker process, once."""
    global _WORKER_TRACE  # the one piece of per-process state a worker holds
    _WORKER_TRACE = trace


def _worker_initialize_from(directory: str) -> None:
    """Load the trace a pool left in ``directory`` into this worker, and leave word it is up.

    The word is an empty file named for this process. Should the pool break, it is how the
    parent tells workers that never started from one that died at work.
    """
    with open(os.path.join(directory, _HANDOFF_TRACE), "rb") as handle:
        _worker_initialize(pickle.load(handle))
    with open(os.path.join(directory, f"{_HANDOFF_STARTED}{os.getpid()}"), "wb"):
        pass


def _trace_handoff(trace: CATrace) -> str:
    """Write the trace where a pool's workers can load it, and return the directory it is in.

    WHY A FILE. A worker is given its start-up arguments through a pipe the parent writes while
    the worker starts, and the parent holds the reading end open until it has written them all
    (``multiprocessing.popen_spawn_posix.Popen._launch``). A worker that dies before reading --
    which is what one does when the calling script has no ``__main__`` guard -- leaves the parent
    writing into a pipe that nothing will ever drain, and once the arguments are larger than the
    pipe's buffer that write never returns. MEASURED with the trace itself as the argument: a
    script without the guard fell back to a serial build at 400 residues and hung for good at
    600. With the trace in a file the argument is a path, the same few dozen bytes at any size.

    The directory is private to this user (``tempfile.mkdtemp``). The caller removes it when the
    pool has gone -- by success, by an error or by Ctrl-C alike (:func:`_build_frames`) -- so
    only a parent killed outright leaves one behind. If the trace cannot be written, nothing
    is left and the ``OSError`` is the caller's to handle.
    """
    directory = tempfile.mkdtemp(prefix="dodo-backbone-")
    try:
        with open(os.path.join(directory, _HANDOFF_TRACE), "wb") as handle:
            pickle.dump(trace, handle, protocol=pickle.HIGHEST_PROTOCOL)
    except BaseException:
        shutil.rmtree(directory, ignore_errors=True)
        raise
    return directory


def _worker_context(created: list[Any]) -> Any:
    """Return a ``spawn`` context whose processes carry :data:`_WORKER_NAME_PREFIX` in their name.

    A process learns its name before it imports anything of the caller's, which is what lets
    :func:`_leave_if_rerun_in_a_starting_worker` recognise one. ``created`` receives each
    process as the pool makes it, so its exit status can be read once the pool has gone.

    ``spawn`` on every platform: a forked child inherits the parent's numba and BLAS thread
    state, which is the classic way to deadlock a scientific Python process.
    """
    import multiprocessing.context

    def named(*args: Any, **kwargs: Any) -> Any:
        process = multiprocessing.context.SpawnProcess(*args, **kwargs)
        process.name = f"{_WORKER_NAME_PREFIX}-{process.name}"
        created.append(process)
        return process

    context = multiprocessing.context.SpawnContext()
    context.Process = named  # type: ignore[assignment,misc]
    return context


def _describe_death(exit_statuses: Sequence[int | None]) -> str:
    """Say, from a broken pool's exit statuses, how the worker that broke it ended.

    A pool that loses a worker terminates the rest (``SIGTERM``), so those statuses say nothing
    and the first other one is the worker that died of its own accord. A negative status is the
    number of the signal that killed the process: -9 is the kernel's out-of-memory kill, or
    ``kill -9``; -11 a segmentation fault.
    """
    import signal

    for status in exit_statuses:
        if status is None or status == 0 or status == -signal.SIGTERM:
            continue
        if status > 0:
            return f"it exited with status {status}"
        try:
            name = signal.Signals(-status).name
        except ValueError:
            name = "an unknown signal"
        return f"it was killed by signal {-status}, {name}"
    return "it was terminated"


def _exit_status(process: Any) -> int | None:
    """Exit status of a finished worker, or ``None`` when it cannot be read any more."""
    try:
        status: int | None = process.exitcode
    except ValueError:  # the process object was closed
        return None
    return status


def _why_no_workers() -> str | None:
    """Return why this process may not start worker processes, or ``None`` when it may.

    Two kinds of process may not, and both are somebody else's worker:

    * A *daemonic* process. ``multiprocessing.Pool`` starts its workers that way, and Python
      refuses a daemonic process children of its own with a bare ``AssertionError`` ("daemonic
      processes are not allowed to have children") -- which is what a caller running
      :func:`rebuild_backbone` inside such a pool got, with every default, once the job was
      large enough for a pool.
    * A process that ``multiprocessing`` is still starting: one whose main module calls
      :func:`rebuild_backbone` as it is imported, in a child of the caller's own pool. Python
      refuses that with a ``RuntimeError``.

    A process that has not imported ``multiprocessing`` is neither.
    """
    process_module = sys.modules.get("multiprocessing.process")
    if process_module is None:
        return None
    current = process_module.current_process()
    if current.daemon:
        return (
            "this process is a daemonic worker of another pool (multiprocessing.Pool starts its "
            "workers that way), and Python does not let a daemonic process start processes of "
            "its own"
        )
    if getattr(current, "_inheriting", False):
        return (
            "this process is itself still being started by multiprocessing, and cannot start "
            "processes of its own until it has finished"
        )
    return None


def _leave_if_rerun_in_a_starting_worker() -> None:
    """End this process, without a word, if it is a build's own worker running the script again.

    Under the ``spawn`` start method a worker begins by importing the main module of the process
    that started it. When that module is a script that calls :func:`rebuild_backbone` as it is
    imported -- no ``if __name__ == "__main__":`` guard -- the worker arrives here, about to do
    the parent's whole job over. It cannot: Python refuses to start processes from one that is
    still starting, so the call would read the input again and then end in a ``RuntimeError``
    and a traceback some seventy lines long (MEASURED: 138 lines on stderr from two workers).
    The parent builds the frames itself once its workers are gone and says why in one warning,
    so the useful thing for this process to do is go, at once.

    ``os._exit`` rather than ``SystemExit``, so that nothing the script wrapped the call in --
    an ``except BaseException``, a ``finally`` that removes files the parent is still using --
    runs on the way out. The status is :data:`_RERUN_EXIT_STATUS`, which the parent reads.

    Only a process this module started (its name says so) that is still being started
    (``multiprocessing`` marks the current process while it imports the main module; verified in
    CPython 3.11, 3.12 and 3.13) is affected. A process that has not imported ``multiprocessing``
    is neither, and is not made to import it.
    """
    process_module = sys.modules.get("multiprocessing.process")
    if process_module is None:
        return
    current = process_module.current_process()
    if getattr(current, "_inheriting", False) and current.name.startswith(_WORKER_NAME_PREFIX):
        os._exit(_RERUN_EXIT_STATUS)


def _worker_build(
    index: int, coordinates: np.ndarray, refine: bool, adjust_ca: str
) -> tuple[int, Structure, _FrameOutcome]:
    """Build one frame in a worker process; returns its index so results can be reordered."""
    if _WORKER_TRACE is None:  # pragma: no cover - the pool always runs the initializer
        raise RuntimeError("worker started without a trace")
    model, outcome = _build_frame_outcome(
        _WORKER_TRACE, coordinates, refine=refine, adjust_ca=adjust_ca
    )
    return index, model, outcome


@dataclass(frozen=True, slots=True)
class _PoolEnd:
    """How one pool of workers ended.

    Attributes
    ----------
    error
        The ``BrokenProcessPool`` the pool raised, or ``None`` when every frame came back.
    n_started
        Workers that loaded the trace and so were ready to build (:func:`_worker_initialize_from`).
    exit_statuses
        Exit status of every worker process the pool created, in the order it created them.
    """

    error: BaseException | None
    n_started: int
    exit_statuses: tuple[int | None, ...]


def _name_the_failed_frame(error: Exception, label: str) -> None:
    """Put the frame an error was raised for in front of its message, with what became of the run.

    The error is changed in place and is still the object, and so the type, that was raised: a
    caller's ``except GeometryError`` catches what it caught before, and a traceback from a
    worker process still hangs off it. Every exception DODO raises, and nearly every other,
    carries its message as its one argument, and that is what is rewritten. One that does not --
    an ``OSError`` with its number and text, say -- is left as it is and given the same words as
    a note where Python has notes (3.11 on).
    """
    stopped = (
        " The build stopped at this frame: no model was returned and nothing was written. To "
        "build the others, leave it out with frames= (--frames on the command line)."
    )
    if len(error.args) == 1 and isinstance(error.args[0], str):
        said = error.args[0].rstrip()
        stop = "" if said.endswith((".", "!", "?")) else "."
        error.args = (f"{label[:1].upper()}{label[1:]}: {said}{stop}{stopped}",)
    elif hasattr(error, "add_note"):
        error.add_note(f"Raised while building {label}.{stopped}")


def _seconds_per_residue(trace: CATrace) -> float | None:
    """Measure what one residue of this trace costs to build, on a piece of its first frame.

    The first :data:`_PROBE_RESIDUES` residues of the first buildable segment are built, with
    refinement, exactly as a frame is (:func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt`),
    and the result is thrown away: what is wanted is the time. MEASURED on the development
    machine: 4.9 ms for the 60 residues of a tidy chain built as 100 frames (81 microseconds a
    residue, where its whole frames come to 80), 15.5 ms for the first 87 of a diffusion
    model's 140 over 20 frames (178, against 236), 15.7 ms for the first 150 of a
    2,414-residue protein over 2 frames (104, against 143). Never more than one part in
    :data:`_PROBE_SHARE` of what the whole job builds, so a small job is not slowed by being
    asked how big it is.

    It is measured on the trace's own coordinates because nothing else says what they cost: the
    same number of residues is five times dearer tangled than tidy. A piece is cheaper per
    residue than the whole of a large system, whose atoms have more neighbours, so this errs
    toward building here.

    Returns ``None`` when there is nothing to measure -- no segment a backbone can be placed
    on -- or the piece cannot be built. Either way the first frame is then built whole and
    timed, and whatever is wrong with it is reported there, with the frame named.
    """
    segment = next((s for s in trace.segments if s.built), None)
    if segment is None:
        return None
    whole_job = trace.n_frames * sum(s.n_residues for s in trace.segments if s.built)
    n = min(_PROBE_RESIDUES, segment.n_residues, whole_job // _PROBE_SHARE)
    if n < 3:
        # Refinement needs three residues, and a job this small is not one a pool could help:
        # its first frame is timed whole instead, as it would be anyway.
        return None
    piece = slice(segment.start, segment.start + n)
    try:
        sample = prepare_ca_trace(
            Structure.from_atom_records(
                xyz=trace.ca_xyz(0)[piece],
                atom_name=["CA"] * n,
                element=["C"] * n,
                residue_name=trace.reference.residue_name[piece].tolist(),
                residue_number=list(range(1, n + 1)),
                chain_id=["A"] * n,
            ),
            break_distance=None,
        )
        prepared = sample.segmented.copy()
        started = time.perf_counter()
        add_backbone_to_rebuilt(prepared, refine=True)
        return (time.perf_counter() - started) / n
    except DodoError:
        return None


def _warm_kernel() -> None:
    """Import the compiled refinement kernel and run it once, so that neither is timed later.

    The first refinement of a process pays for importing numba and for loading the kernel's
    compiled code from its cache -- or for compiling it, the first time ever. MEASURED on the
    development machine: 0.23 s to import, 0.07 s to load, 3.4 s to compile, against 0.012 s to
    build a tidy 140-residue frame and 0.033 s for one of a diffusion model's.
    :func:`_build_frames` times its first frame to decide whether the rest are worth a pool,
    and with those costs inside it the frame looked ten times dearer than it is or more, so a
    job of twenty small frames was handed to eighteen processes it did not need.

    One refinement of a four-residue trace touches every compiled entry point. It changes nothing
    about any frame built afterwards: the kernel is a pure function of what it is given.
    """
    from .backbone_refine import _load_kernel, refine_backbone
    from .ca_backbone import backbone_from_ca

    if _load_kernel() is None:
        return
    ca = np.array(
        [[0.0, 0.0, 0.0], [3.81, 0.0, 0.0], [5.1, 3.585, 0.0], [8.91, 3.585, 0.5]],
        dtype=np.float64,
    )
    placed = backbone_from_ca(ca)
    refine_backbone(ca, placed.n_xyz, placed.c_xyz, max_sweeps=1)


def _build_frames(
    trace: CATrace,
    *,
    refine: bool,
    adjust_ca: str = ADJUST_REPAIR,
    workers: int | None,
    advance: Callable[[int], None] | None = None,
    events: list[str] | None = None,
    frame_labels: Sequence[str] | None = None,
) -> tuple[list[Structure], int, list[_FrameOutcome]]:
    """Build every frame of a trace, in this process or across several.

    Returns the models in frame order, the number of processes used (the pool's size when
    one was used; the first frame, built here to time it, is not counted against that), and
    what each frame's build measured, in the same order.
    ``advance`` is called with residue counts as work completes -- per region when building
    here, per frame when a pool does it -- so a progress bar over ``buildable residues x frames``
    moves either way. ``events`` receives, in words, anything that changed how the frames were
    built -- a pool that could not start, say -- for the report's notes.

    The pool uses the ``spawn`` start method on every platform (:func:`_worker_context`), and the
    measured cost of a clean start is 0.51 s for a pool of 2, 0.55 s for 4, 0.63 s for 8 and
    0.82 s for 18 (see :data:`_PARALLEL_WORTH_SECONDS`). Each worker loads the
    trace once, from a file (:func:`_trace_handoff`), without the per-frame coordinates (those
    travel with the frame they belong to), and returns the finished structure; frame ``i`` is
    built from exactly what the serial path would build it from, so the two are bit-identical.

    WHEN A FRAME CANNOT BE BUILT the build stops and the error leaves as the type it was raised
    as, in this process or in a worker, with the frame named in front of its message
    (:func:`_name_the_failed_frame`): ``frame_labels`` supplies the names, one per frame, and
    ``"frame i"`` by position stands in without them. The frames already built are discarded
    with it. A report that held some of the frames asked for would write a file whose models no
    longer line up with the trajectory they came from, and nothing downstream could tell.
    """
    n_frames = trace.n_frames
    buildable = sum(s.n_residues for s in trace.segments if s.built)

    def failed(error: Exception, index: int) -> None:
        """Name frame ``index`` on an error its build raised. One frame alone needs no name."""
        if frame_labels is not None:
            _name_the_failed_frame(error, frame_labels[index])
        elif n_frames > 1:
            _name_the_failed_frame(error, f"frame {index}")

    def serially(indices: range) -> list[tuple[Structure, _FrameOutcome]]:
        built_here: list[tuple[Structure, _FrameOutcome]] = []
        for index in indices:
            try:
                built_here.append(
                    _build_frame_outcome(
                        trace,
                        trace.ca_xyz(index)
                        if (trace.ca_frames is not None or index != 0)
                        else None,
                        refine=refine,
                        adjust_ca=adjust_ca,
                        on_region_done=advance,
                    )
                )
            except Exception as error:
                failed(error, index)
                raise
        return built_here

    def unzip(
        built: list[tuple[Structure, _FrameOutcome]],
    ) -> tuple[list[Structure], list[_FrameOutcome]]:
        return [model for model, _ in built], [outcome for _, outcome in built]

    done: list[tuple[Structure, _FrameOutcome]] = []
    if workers is None:
        count = 1
        if refine and n_frames > 1:
            # The kernel is brought up BEFORE any clock starts: importing and loading it is a
            # one-off cost of this process, not of a frame, and timing it made every frame look
            # several times dearer than it is (see `_warm_kernel`). Then a piece of the first
            # frame says what a residue of this trace costs, and so whether the whole job is
            # plainly worth a pool. (Without refinement a frame is placement alone, cheap
            # enough that timing the first one whole costs nothing worth saving.)
            _warm_kernel()
            if (os.cpu_count() or 1) > 1:
                count = choose_workers(
                    None,
                    n_frames=n_frames,
                    n_residues=buildable,
                    seconds_per_residue=_seconds_per_residue(trace),
                )
        if count == 1:
            # Not plainly worth a pool. Build the first frame here -- it is needed either way --
            # and let its measured cost decide about the rest.
            started = time.perf_counter()
            done = serially(range(min(1, n_frames)))
            seconds = time.perf_counter() - started
            count = choose_workers(None, n_frames=n_frames, seconds_per_frame=seconds)
    else:
        count = choose_workers(workers, n_frames=n_frames)
    pending = range(len(done), n_frames)
    if count == 1 or not pending:
        models_here, outcomes_here = unzip([*done, *serially(pending)])
        return models_here, 1, outcomes_here

    obstacle = _why_no_workers()
    if obstacle is not None:
        # A pool was wanted and cannot be had. The frames are the same wherever they are built,
        # so build them here rather than fail over a question of speed -- on the record always,
        # and aloud when the caller named the number of workers and is not getting it.
        said = (
            f"The frames were built in this process, not by {count} worker processes: {obstacle}."
        )
        if events is not None:
            events.append(said)
        if workers is not None:
            warnings.warn(
                f"{said} Pass workers=1 to build here without this warning.",
                RuntimeWarning,
                stacklevel=3,
            )
        models_here, outcomes_here = unzip([*done, *serially(pending)])
        return models_here, 1, outcomes_here

    import concurrent.futures
    import concurrent.futures.process
    from dataclasses import replace as _replace

    models: list[Structure | None] = [None] * n_frames
    outcomes: list[_FrameOutcome | None] = [None] * n_frames
    for index, (model, outcome) in enumerate(done):
        models[index] = model
        outcomes[index] = outcome

    def in_pool(directory: str, indices: Sequence[int], size: int) -> _PoolEnd:
        """Build ``indices`` in a pool of ``size``; say how the pool ended, if it broke."""
        created: list[Any] = []
        broke: BaseException | None = None
        try:
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=size,
                mp_context=_worker_context(created),
                initializer=_worker_initialize_from,
                initargs=(directory,),
            ) as pool:
                futures = {
                    pool.submit(_worker_build, index, trace.ca_xyz(index), refine, adjust_ca): index
                    for index in indices
                }
                try:
                    for future in concurrent.futures.as_completed(futures):
                        try:
                            index, model, outcome = future.result()
                        except concurrent.futures.process.BrokenProcessPool:
                            raise  # the pool's failure, not this frame's: handled below
                        except Exception as error:
                            failed(error, futures[future])
                            raise
                        models[index] = model
                        outcomes[index] = outcome
                        if advance is not None:
                            advance(buildable)
                except BaseException:
                    for future in futures:
                        future.cancel()
                    raise
        except concurrent.futures.process.BrokenProcessPool as exc:
            broke = exc
        # Read after the pool has gone: leaving the block above joins every worker. The word
        # each worker left is counted and cleared, so a later pool in this directory counts
        # its own.
        n_started = 0
        for process in created:
            marker = os.path.join(directory, f"{_HANDOFF_STARTED}{process.pid}")
            if os.path.exists(marker):
                n_started += 1
                os.remove(marker)
        return _PoolEnd(
            error=broke,
            n_started=n_started,
            exit_statuses=tuple(_exit_status(process) for process in created),
        )

    def name_of(index: int) -> str:
        return frame_labels[index] if frame_labels is not None else f"frame {index}"

    def finish_after_a_death(directory: str, first: _PoolEnd) -> None:
        """Build the frames a broken pool left unbuilt, in new workers, keeping those it finished.

        Never in this process: whatever killed a worker -- memory, a crash in compiled code --
        would kill the caller's process the same way. The frames that were under way when the
        worker died are built one to a pool, so that if one of them is the cause it dies alone
        and can be named; two deaths with the same frame under way end the run with an error.

        WHICH FRAMES WERE UNDER WAY is not something a pool reports, but it hands frames to its
        workers in the order they were submitted (``concurrent.futures.process``: work ids and
        the call queue are both first-in first-out), and a worker builds one at a time. So the
        frames started are a leading run of those submitted, and the ones started and not
        finished are among the first ``count`` unfinished. A frame that slips past that guess
        breaks the next pool and is caught on the following round.
        """
        n_kept = sum(models[index] is not None for index in pending)
        cause = _describe_death(first.exit_statuses)
        warnings.warn(
            f"A worker process died while the frames were being built ({cause}). The {n_kept} "
            f"frame(s) finished by then were kept; the other {len(pending) - n_kept} are being "
            f"built again in new worker processes.",
            RuntimeWarning,
            stacklevel=4,
        )
        n_deaths = 1
        while True:
            unfinished = [index for index in pending if models[index] is None]
            under_way, rest = unfinished[:count], unfinished[count:]
            for index in under_way:
                alone = in_pool(directory, [index], 1)
                if alone.error is None:
                    continue
                n_built = sum(model is not None for model in models)
                if not alone.n_started:
                    raise BuildError(
                        f"A worker process died while the frames were being built ({cause}), "
                        f"and a new one could not be started to build {name_of(index)} again "
                        f"({alone.error}). {n_built} of {n_frames} frame(s) had been built; none "
                        f"was returned and nothing was written."
                    )
                raise BuildError(
                    f"{name_of(index)[:1].upper()}{name_of(index)[1:]} could not be built: a "
                    f"worker process died while it was under way ({cause}), and the worker "
                    f"that then built it on its own died too "
                    f"({_describe_death(alone.exit_statuses)}). {n_built} of {n_frames} frame(s) "
                    f"had been built; none was returned and nothing was written. A process "
                    f"that dies without raising an error has usually run out of memory or "
                    f"crashed in compiled code. Leave the frame out with frames= (--frames on "
                    f"the command line) to build the others."
                )
            if rest and in_pool(directory, rest, min(count, len(rest))).error is not None:
                n_deaths += 1
                continue
            break
        if events is not None:
            times = "once" if n_deaths == 1 else f"{n_deaths} times"
            events.append(
                f"A worker process died {times} while the frames were being built ({cause}). "
                f"The {n_kept} frame(s) finished before the first death were kept and the other "
                f"{len(pending) - n_kept} were built again in new worker processes; every frame "
                f"asked for is in the result."
            )

    def here_instead(why: str, *, advice: str) -> tuple[list[Structure], int, list[_FrameOutcome]]:
        """Build what the pool did not, in this process; say why aloud and on the record."""
        if events is not None:
            events.append(f"{why} The frames were built in this process instead.")
        warnings.warn(
            f"{why} Building the frames in this process instead. {advice}",
            RuntimeWarning,
            stacklevel=4,
        )
        models_here, outcomes_here = unzip([*done, *serially(pending)])
        return models_here, 1, outcomes_here

    try:
        directory = _trace_handoff(_replace(trace, ca_frames=None))
    except OSError as exc:
        return here_instead(
            f"The trace could not be written where worker processes would load it ({exc}).",
            advice="Pass workers=1 to build here without this warning.",
        )
    try:
        end = in_pool(directory, pending, count)
        if end.error is not None and end.n_started:
            # Workers came up and one died at work: a different thing from never starting.
            finish_after_a_death(directory, end)
            end = _PoolEnd(error=None, n_started=end.n_started, exit_statuses=end.exit_statuses)
    finally:
        shutil.rmtree(directory, ignore_errors=True)
    if end.error is not None and _RERUN_EXIT_STATUS in end.exit_statuses:
        # The calling script itself: see _leave_if_rerun_in_a_starting_worker, which is where a
        # worker gave that status. Nothing was built by a worker, so nothing built is lost.
        return here_instead(
            "Parallel workers could not start, because the script that called rebuild_backbone "
            "runs it as the script is imported: every worker process imports that script to "
            "start, and would have run the call again.",
            advice='Put the call under `if __name__ == "__main__":` to build in parallel, or '
            "pass workers=1.",
        )
    if end.error is not None:
        # No worker got as far as loading the trace, and none said why by its exit status.
        return here_instead(
            f"Parallel workers could not start ({end.error} Their exit statuses: "
            f"{', '.join(str(status) for status in end.exit_statuses) or 'none'}).",
            advice="If you called rebuild_backbone from a script, put the call under "
            '`if __name__ == "__main__":`, or pass workers=1.',
        )
    built = [model for model in models if model is not None]
    measured = [outcome for outcome in outcomes if outcome is not None]
    if len(built) != n_frames or len(measured) != n_frames:  # pragma: no cover - see above
        raise BuildError("A worker returned no model for some frame.")
    return built, count, measured


def _kernel_unavailable_reason() -> str | None:
    """Return why the compiled refinement kernel cannot be used, or ``None`` when it can.

    :func:`~dodo.construct.backbone_refine.refine_backbone` falls back to a pure-numpy path --
    tens of times slower, see ``backbone_refine.NUMPY_PATH_COST`` -- when the kernel module fails
    to import, so that a platform without numba can still rebuild. It says so on its result; this
    names the reason for a caller that wants it without having refined anything. MEASURED cause on
    the development machine: a stray ``timeit.py`` in a script's directory shadowing the
    standard-library module numba imports, which made every frame 10x slower (as the ratio then
    was) with no visible sign.

    This is the PROCESS's verdict on the kernel module. It cannot see a single region falling back
    because it overflowed the kernel's neighbour tables; that is per region, and is on
    :attr:`~dodo.construct.ca_backbone.BackboneResult.refinements`.
    """
    from .backbone_refine import _load_kernel, kernel_import_error

    # The loader's own verdict, cached for the life of the process, is what refinement used; a
    # fresh import here would only say what would happen NOW. So consult that first -- and the
    # error it kept, if it kept one -- and reproduce the import only when it did not.
    if _load_kernel() is not None:
        return None
    recorded = kernel_import_error()
    if recorded is not None:
        return recorded
    try:
        import importlib

        importlib.import_module("dodo.construct.backbone_kernel")
    except Exception as exc:  # the loader swallows exactly this broadly
        return f"{type(exc).__name__}: {exc}"
    return "the loader recorded a failed import earlier in this process"


def _same_file(first: Path, second: Path) -> bool:
    """Whether two paths name one file, on this filesystem.

    ``os.path.samefile`` when both exist, which is what catches a hard link or a different-case
    spelling on a case-insensitive volume (macOS's default; ``Path.resolve`` does not fold case).
    Resolved-path equality otherwise, since a file that does not exist yet has no identity to
    compare.
    """
    try:
        return os.path.samefile(first, second)
    except OSError:
        return first.resolve() == second.resolve()


def check_output_paths(
    path: str | Path,
    *,
    topology_path: str | Path | None = None,
    structure: str | Path | None = None,
    trajectory: str | Path | None = None,
) -> tuple[Path, Path | None]:
    """Decide where a report writes, and refuse anything that would overwrite an input.

    Called by :meth:`CATraceReport.write` and, so that a long build does not run before the
    refusal, by the command line before it builds.

    Parameters
    ----------
    path
        The output. ``.xtc`` means a trajectory plus a topology PDB.
    topology_path
        Where the topology goes beside an ``.xtc``; defaults to the ``.xtc`` path with ``.pdb``
        in its place. Refused for any other output format rather than ignored.
    structure, trajectory
        The inputs the report was built from, when they were files.

    Returns
    -------
    tuple[Path, Path | None]
        The output path and the topology path, the latter ``None`` unless the output is XTC.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If the output is a gzipped XTC name (the format is already compressed and DODO does not
        gzip it), if a topology is asked for beside a non-XTC output, or if the output or the
        topology is the same file as an input.
    """
    from ..io.xtc import XTC_SUFFIXES

    target = Path(path)
    suffixes = [s.lower() for s in target.suffixes]
    if len(suffixes) >= 2 and suffixes[-1] == ".gz" and suffixes[-2] in XTC_SUFFIXES:
        raise InvalidParameterError(
            f"{target}: XTC is already a compressed format and DODO does not gzip it; write to "
            f"a plain .xtc name."
        )
    topology: Path | None = None
    if target.suffix.lower() in XTC_SUFFIXES:
        topology = target.with_suffix(".pdb") if topology_path is None else Path(topology_path)
        if _same_file(topology, target):
            raise InvalidParameterError(
                f"The topology path {topology} is the trajectory path itself."
            )
    elif topology_path is not None:
        raise InvalidParameterError(
            f"topology_path applies only to .xtc output, which carries no atom names of its own; "
            f"{target} is not XTC, so {topology_path} would never be written."
        )
    inputs = [
        (Path(source), label)
        for source, label in (
            (structure, "the input structure"),
            (trajectory, "the input trajectory"),
        )
        if source is not None
    ]
    for candidate, what in ((target, "The output"), (topology, "The topology")):
        if candidate is None:
            continue
        for source, label in inputs:
            if _same_file(candidate, source):
                raise InvalidParameterError(
                    f"{what} path {candidate} is {label}. DODO will not overwrite the file it was "
                    f"given; choose another path."
                )
    if topology is not None and topology_path is None and topology.exists():
        # The one output path nobody named. Writing `run.xtc` after `run.pdb` replaced the
        # multi-model PDB of the first write with a one-model topology, without a word. A path
        # that WAS named is overwritten like any other output: naming it is the way to say so.
        raise InvalidParameterError(
            f"The topology path {topology} already exists. It is only the default name beside "
            f"{target}, not a path that was given, so DODO will not overwrite it. To replace "
            f"it, name it: topology_path={str(topology)!r} (--topology-out {topology} on the "
            f"command line); or name another path for the topology."
        )
    return target, topology


def _require_known_formats(target: Path, topology: Path | None) -> None:
    """Refuse an output whose extension names no format DODO writes.

    The structure writers send every name they do not recognise to the PDB writer, which is how
    ``report.write("run.dcd")`` came to put PDB records in a file named as a CHARMM trajectory,
    and say nothing. Kept apart from :func:`check_output_paths` because the command line calls
    that first and then gives this refusal in its own words, naming its own command.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
    """
    from ..io import _CIF_SUFFIXES, _PDB_SUFFIXES, _format_suffix
    from ..io.xtc import XTC_SUFFIXES

    structures = ".pdb or .ent for PDB, .cif or .mmcif for mmCIF (either may be followed by .gz)"

    def named(path: Path) -> str:
        suffix = _format_suffix(path)
        return f"{suffix!r} is none of those" if suffix else "this name has no extension"

    def is_structure(path: Path) -> bool:
        return _format_suffix(path) in _PDB_SUFFIXES | _CIF_SUFFIXES

    if topology is None and not is_structure(target):
        raise InvalidParameterError(
            f"Cannot write {str(target)!r}: the format is chosen from the extension, which has "
            f"to be {structures}, or .xtc for a trajectory with a topology file beside it; "
            f"{named(target)}."
        )
    if topology is not None:
        if target.suffix.lower() not in XTC_SUFFIXES:  # pragma: no cover - check_output_paths
            raise InvalidParameterError(f"{target} is not an .xtc name, so it has no topology.")
        if not is_structure(topology):
            raise InvalidParameterError(
                f"Cannot write the topology {str(topology)!r}: it is a structure file, so its "
                f"extension has to be {structures}; {named(topology)}."
            )


#: What to do about a topology that PDB cannot hold, for the messages that refuse one.
_MMCIF_TOPOLOGY_REMEDY: str = (
    "Give the topology an mmCIF name, which has no such limit, with topology_path= "
    "(--topology-out NAME.cif on the command line), or translate the coordinates toward the "
    "origin."
)


def _refuse_what_pdb_cannot_hold(
    xyz: np.ndarray,
    structure: Structure,
    destination: Path,
    *,
    what: str,
    consequence: str,
    remedy: str,
    frame_labels: Sequence[str] | None = None,
) -> None:
    """Raise if ``destination`` is a PDB name and a coordinate in ``xyz`` is outside PDB's columns.

    ``xyz`` is ``(n_atoms, 3)`` or ``(n_frames, n_atoms, 3)``, its atoms those of ``structure``
    (one per residue when ``what`` is ``"alpha carbon"``). The range is the writer's own
    (``dodo.io.write._COORD_MIN`` to ``_COORD_MAX``, what ``%8.3f`` holds), so this refuses
    exactly what the writer would, earlier and saying what to do about it.

    Raises
    ------
    ~dodo.exceptions.StructureFileError
        The type the writer raises for the same coordinates.
    """
    from ..io import _CIF_SUFFIXES, _format_suffix
    from ..io.write import _COORD_MAX, _COORD_MIN

    if _format_suffix(destination) in _CIF_SUFFIXES:
        return
    stacked = xyz if xyz.ndim == 3 else xyz[None]
    outside = ((stacked < _COORD_MIN) | (stacked > _COORD_MAX)).any(axis=2)
    if not outside.any():
        return
    frame, atom = (int(value) for value in np.argwhere(outside)[0])
    residue = atom if what == "alpha carbon" else int(structure.residue_index[atom])
    x, y, z = (float(value) for value in stacked[frame, atom])
    where = ""
    if stacked.shape[0] > 1:
        label = frame_labels[frame] if frame_labels is not None else f"frame {frame}"
        where = f" in {label}"
    raise StructureFileError(
        f"{int(outside.sum())} {what}(s) lie outside the range a PDB file's coordinate columns "
        f"can hold ({_COORD_MIN} to {_COORD_MAX} A) -- the first is in residue "
        f"{structure.residue_label(residue)}{where}, at ({x:.1f}, {y:.1f}, {z:.1f}) -- "
        f"{consequence}. {remedy}"
    )


@dataclass(slots=True)
class CATraceReport:
    """What :func:`rebuild_backbone` produced, and what it had to decide along the way.

    Attributes
    ----------
    models
        One structure per frame, each with the input's alpha carbons -- moved where
        :attr:`adjustment` says they were -- and a placed backbone.
    trace
        The segmented trace every model was built from.
    frame_indices
        Which frame of the trajectory, or which model of the file (0-based), each model came
        from; ``(0,)`` for a single structure.
    model_numbers
        The file's own numbers for the models built, when the input was a multi-model file:
        positional from 1 for PDB, ``pdbx_PDB_model_num`` for mmCIF. Empty otherwise.
    n_models_in_file
        How many models the input file holds, or ``None`` when a trajectory supplied the frames.
    ensemble
        Whether the input was a set of frames -- a trajectory or a multi-model file -- rather
        than one structure. Decides whether the output is written as MODEL records.
    workers
        Processes that built the frames; 1 means this one.
    trajectory
        The trajectory frames as read, when there was one -- times, steps and cells travel with
        the models when they are written back to XTC.
    refined
        Whether refinement ran.
    ca_ca_min, ca_ca_max
        The shortest and longest virtual bond built across, over every frame, in Angstroms --
        of the trace AS GIVEN, before any alpha carbon was moved.
    n_long_bonds
        Virtual bonds of the trace as given longer than :data:`PEPTIDE_REACH`, summed over
        frames: a peptide unit cannot span these exactly, so unless the alpha carbons are
        adjusted a bond comes out long there.
    n_short_bonds
        Virtual bonds of the trace as given shorter than :data:`SHORTEST_PEPTIDE_CA_CA`, summed
        over frames: no real peptide is this short, so unless the alpha carbons are adjusted
        backbone atoms crowd there.
    adjustment
        What moving alpha carbons came to, summed over frames
        (:class:`~dodo.construct.ca_adjust.CAAdjustment`): the level asked for, how many alpha
        carbons moved and how far, and what was wrong with the trace as given. Everything else
        here that is MEASURED -- the peptide bonds, :attr:`diagnosis`, :attr:`contacts` -- is
        measured on :attr:`models`, so after the adjustment.
    n_peptide_bonds
        Peptide C(i)-N(i+1) bonds built and measured in :attr:`models`, summed over frames.
    n_peptide_bonds_short, n_peptide_bonds_long
        How many of those are shorter, and longer, than the window ``dodo validate`` accepts
        (:func:`peptide_bond_window`). MEASURED on the coordinates returned, not inferred from the
        alpha-carbon spacing, so they are the counts the validator gives for the same models.
        Separate from the two counts above, which are about the INPUT: a trace can have no
        virtual bond a peptide cannot span and still have peptide bonds outside the window,
        because a trans unit flexes its two angles to keep its bonds exact only over 3.687 to
        3.924 A between alpha carbons, and outside that the rest lands in this bond. They do
        not decide :attr:`ok`.
    c_n_min, c_n_max
        The shortest and longest peptide bond built, in Angstroms; NaN when none was built.
    n_cis_units
        Peptide units built cis because their alpha carbons are closer than 3.30 A, summed over
        frames. See the module docstring.
    diagnosis
        What the alpha carbons offered and what was built on them, summed over frames
        (:class:`~dodo.construct.ca_backbone.TraceDiagnosis`): every link classed by its spacing
        as a real cis peptide's, one a trans peptide spans, or one no peptide spans; the units
        built cis split into real spacing and fallback, and how many precede a proline; the
        residues whose N-CA-C is out of range and those the alpha carbons force there; and the
        non-glycine residues built with a positive phi. The properties below read it. None of
        it decides :attr:`ok`.
    contacts
        The contacts the models were finished with, summed over frames
        (:class:`~dodo.construct.ca_backbone.LeftoverContacts`): every pair of atoms, at least
        one of them in a residue given a backbone, that ``dodo validate`` will report as too
        close in :attr:`models` -- COUNTED on the models returned, by the validator's own
        rule, so the count is the validator's. How many, split by whether the two residues
        are neighbours in a chain, further apart, or one of them a residue left as an alpha
        carbon; the closest pair; and the deepest few. Refinement and the clash polish clear
        what they can, and what is here is what they could not. It does not decide :attr:`ok`.
    closest_contact_model
        Which of :attr:`models` (0-based) holds :attr:`contacts`' closest pair; ``None`` when
        there is no contact.
    n_refinements
        Segment refinements run, summed over frames (zero with ``refine=False``).
    n_numpy_refinements
        How many of those ran on the pure-numpy path although the compiled kernel was wanted --
        the kernel could not be imported, or the segment overflowed its neighbour tables. The
        reason is in :attr:`notes`.
    n_unconverged
        How many stopped at the sweep limit rather than on the objective.
    source
        The structure file the trace came from, when it came from a file.
    notes
        Everything inferred or discarded, from the trace and the run.
    """

    models: list[Structure]
    trace: CATrace
    frame_indices: tuple[int, ...]
    trajectory: XTCTrajectory | None
    refined: bool
    ca_ca_min: float
    ca_ca_max: float
    n_long_bonds: int
    n_short_bonds: int
    source: Path | None = None
    notes: list[str] = field(default_factory=list)
    model_numbers: tuple[int, ...] = ()
    n_models_in_file: int | None = None
    ensemble: bool = False
    workers: int = 1
    n_peptide_bonds: int = 0
    n_peptide_bonds_short: int = 0
    n_peptide_bonds_long: int = 0
    c_n_min: float = float("nan")
    c_n_max: float = float("nan")
    n_cis_units: int = 0
    n_refinements: int = 0
    n_numpy_refinements: int = 0
    n_unconverged: int = 0
    diagnosis: TraceDiagnosis = field(default_factory=TraceDiagnosis)
    contacts: LeftoverContacts = field(default_factory=LeftoverContacts)
    closest_contact_model: int | None = None
    adjustment: CAAdjustment = field(default_factory=CAAdjustment)

    @property
    def n_contacts(self) -> int:
        """Atom pairs ``dodo validate`` will report as too close, summed over frames."""
        return self.contacts.count

    @property
    def closest_contact(self) -> float:
        """The smallest separation among them, in Angstroms; NaN when there is none."""
        closest = self.contacts.closest
        return float("nan") if closest is None else closest.separation

    @property
    def n_links(self) -> int:
        """Virtual bonds a backbone was built across, summed over frames."""
        return self.diagnosis.n_links

    @property
    def n_real_cis_links(self) -> int:
        """Those with the spacing of a real cis peptide (2.70 to 3.20 A)."""
        return self.diagnosis.n_real_cis

    @property
    def n_trans_span_links(self) -> int:
        """Those a trans peptide spans with a sound C-N bond (3.608 to 4.009 A)."""
        return self.diagnosis.n_trans_span

    @property
    def n_unspanned_links(self) -> int:
        """Those no peptide spans. A backbone was built across them all the same."""
        return self.diagnosis.n_unspanned

    @property
    def fraction_real_cis_links(self) -> float:
        """:attr:`n_real_cis_links` as a share of :attr:`n_links`; 0 with none."""
        return self.diagnosis.fraction_real_cis

    @property
    def fraction_trans_span_links(self) -> float:
        """:attr:`n_trans_span_links` as a share of :attr:`n_links`; 0 with none."""
        return self.diagnosis.fraction_trans_span

    @property
    def fraction_unspanned_links(self) -> float:
        """:attr:`n_unspanned_links` as a share of :attr:`n_links`; 0 with none."""
        return self.diagnosis.fraction_unspanned

    @property
    def n_forced_angles(self) -> int:
        """Residues whose alpha carbons leave N-CA-C no sound value, summed over frames."""
        return self.diagnosis.n_angles_forced

    @property
    def probably_mirrored(self) -> bool:
        """Whether the built backbone has the wrong hand for a protein (or none)."""
        return self.diagnosis.probably_mirrored

    @property
    def segments(self) -> tuple[TraceSegment, ...]:
        """Every segment of the trace, in residue order."""
        return self.trace.segments

    @property
    def n_frames(self) -> int:
        """Models built."""
        return len(self.models)

    @property
    def n_residues_with_backbone(self) -> int:
        """Residues of the trace that received N, C and O."""
        return sum(s.n_residues for s in self.segments if s.built)

    @property
    def ca_only_residues(self) -> tuple[TraceSegment, ...]:
        """Segments of one residue, left as an alpha carbon alone."""
        return tuple(s for s in self.segments if not s.built)

    @property
    def n_peptide_bonds_outside(self) -> int:
        """Peptide bonds built outside the window ``dodo validate`` accepts, short and long."""
        return self.n_peptide_bonds_short + self.n_peptide_bonds_long

    @property
    def ok(self) -> bool:
        """True when every residue of the trace received a full backbone.

        Residues the input had no alpha carbon for are not counted against this: they were never
        part of the trace. A residue that stands alone within its chain is, because the user asked
        for a backbone and did not get one there.

        Peptide bonds outside the validator's window (:attr:`n_peptide_bonds_outside`) are NOT
        counted against it. They follow from the input's spacing, not from anything left unbuilt,
        and are reported in their own right. Nor are the contacts the models were finished with
        (:attr:`n_contacts`): every residue there has its backbone, and they too are reported.
        """
        return not self.ca_only_residues

    def _adjustment_line(self, per: str) -> str:
        """Say, in one line of the summary, what was done to the alpha carbons."""
        from ..constants import CA_CLASH_DISTANCE
        from .backbone_refine import trans_flex_range
        from .ca_adjust import STRICT_ANGLE_WINDOW, STRICT_PROLINE_ANGLE_MAX

        done = self.adjustment
        asked = f"adjust_ca={done.level!r}"
        if done.level == ADJUST_OFF:
            return f"  every alpha carbon is exactly where it was given ({asked})"
        if not done.moved:
            return f"  no alpha carbon needed moving: every one is where it was given ({asked})"
        if done.level == ADJUST_STRICT:
            low, high = trans_flex_range()
            why = "into the spacings and angles real structures keep to"
            links = f"were outside the {low:.3f}-{high:.3f} A a peptide spans with exact bonds"
            angles = (
                f"the virtual bonds met outside {STRICT_ANGLE_WINDOW[0]:.0f}-"
                f"{STRICT_ANGLE_WINDOW[1]:.0f} degrees ({STRICT_PROLINE_ANGLE_MAX:.0f} at most at "
                f"a proline, and less before one)"
            )
        else:
            why = "so that a backbone can be built on them"
            links = "were a distance apart no peptide spans"
            angles = "the virtual bonds met at an angle no sound N-CA-C fits"
        line = (
            f"  {done.n_moved} of {done.n_atoms} alpha carbon(s){per} moved {why} ({asked}): "
            f"root-mean-square {done.rms_shift:.2f} A over all of them, {done.max_shift:.2f} A "
            f"at most, {done.n_over_half} further than 0.5 A. As given, {done.n_links} bonded "
            f"pair(s) {links}, at {done.n_angles} residue(s) {angles}, and {done.n_contacts} "
            f"unbonded pair(s) were closer than {CA_CLASH_DISTANCE:.2f} A"
        )
        if done.n_twists:
            line += (
                f"; at {done.n_twists} link(s) into a proline the chain was twisted in a way that "
                f"puts the residue before it in the ring"
            )
        if done.n_cis_refused:
            line += (
                f"; {done.n_cis_refused} pair(s) at a cis peptide's spacing were made trans, "
                f"a link beside each being unsound"
            )
        return line + ". adjust_ca='off' keeps every alpha carbon where it was given"

    def summary(self) -> str:
        """Multi-line human-readable summary, in the style of the pipeline's report."""
        n_res = self.trace.n_residues
        built = self.n_residues_with_backbone
        n_built = sum(1 for s in self.segments if s.built)
        lines = [
            f"{self.n_frames} model(s), {built}/{n_res} residue(s) given a full backbone across "
            f"{n_built}/{len(self.segments)} segment(s)"
        ]
        if self.n_models_in_file is not None and self.n_models_in_file > 1:
            which = ""
            if self.n_frames < self.n_models_in_file:
                shown = ", ".join(str(n) for n in self.model_numbers[:8])
                more = ", ..." if len(self.model_numbers) > 8 else ""
                which = f": model(s) {shown}{more}"
            lines.append(
                f"  built {self.n_frames} of the {self.n_models_in_file} model(s) in the "
                f"file{which}"
            )
        if self.workers > 1:
            lines.append(f"  frames built in parallel by {self.workers} processes")
        lines += [f"  {segment}" for segment in self.segments]
        per = " over all frames" if self.n_frames > 1 else ""
        bond_line = (
            f"  CA-CA virtual bonds built across span {self.ca_ca_min:.2f}-{self.ca_ca_max:.2f} A"
            + (" as given" if self.adjustment.moved else "")
        )
        if self.n_long_bonds or self.n_short_bonds:
            parts = []
            if self.n_long_bonds:
                parts.append(
                    f"{self.n_long_bonds} longer than {PEPTIDE_REACH:.2f} A, which a peptide unit "
                    f"cannot span exactly"
                )
            if self.n_short_bonds:
                parts.append(
                    f"{self.n_short_bonds} shorter than {SHORTEST_PEPTIDE_CA_CA:.2f} A, the "
                    f"shortest a real peptide allows"
                )
            bond_line += f"; {'; '.join(parts)}{per}"
        lines.append(bond_line)
        lines.append(self._adjustment_line(per))
        if self.n_peptide_bonds:
            low, high = peptide_bond_window()
            built_line = (
                f"  {self.n_peptide_bonds} peptide C-N bond(s) built{per}, "
                f"{self.c_n_min:.3f}-{self.c_n_max:.3f} A"
            )
            if self.n_peptide_bonds_outside:
                built_line += (
                    f"; {self.n_peptide_bonds_outside} outside the {low:.3f}-{high:.3f} A that "
                    f"`dodo validate` accepts ({self.n_peptide_bonds_short} short, "
                    f"{self.n_peptide_bonds_long} long). A trans peptide unit flexes to span "
                    f"3.687-3.924 A between alpha carbons with exact bonds; a virtual bond "
                    f"outside that lands the rest in this bond"
                )
            else:
                built_line += (
                    f", all inside the {low:.3f}-{high:.3f} A that `dodo validate` accepts"
                )
            lines.append(built_line)
        found = self.diagnosis
        if found.n_links:
            lines.append(
                f"  of {found.n_links} virtual bond(s) built across{per}: "
                f"{found.n_trans_span} ({found.fraction_trans_span:.1%}) a length a trans peptide "
                f"spans, {found.n_real_cis} ({found.fraction_real_cis:.1%}) that of a real cis "
                f"peptide, {found.n_unspanned} ({found.fraction_unspanned:.1%}) a length no "
                f"peptide spans"
            )
            if found.fraction_unspanned > UNSPANNED_WORTH_SAYING:
                lines.append(
                    "  MORE THAN A TENTH of the virtual bonds are a length no peptide spans. "
                    "Atoms were placed across them and what they make there is not a protein "
                    "backbone. "
                    + (
                        "The alpha carbons were left as given (adjust_ca='off'): the default, "
                        "adjust_ca='repair', moves the ones no backbone can be built on, by "
                        "the least that will do"
                        if self.adjustment.level == ADJUST_OFF
                        else "Adjusting the alpha carbons did not bring them into range (see "
                        "the notes): disregard those stretches"
                    )
                )
        left = self.contacts
        if left.closest is not None:
            where = [
                f"{count} {between}"
                for count, between in (
                    (left.between_neighbours, "between neighbouring residues"),
                    (left.between_others, "between residues further apart"),
                    (left.against_fixed, "against a residue left as an alpha carbon"),
                )
                if count
            ]
            pair = left.closest
            holder = self.models[self.closest_contact_model or 0]
            which = (
                f", in model {(self.closest_contact_model or 0) + 1} of those built"
                if self.n_frames > 1
                else ""
            )
            cleared = (
                "which refinement and the clash polish did not clear"
                if self.refined
                else "and refinement, which clears what it can of them, was skipped"
            )
            lines.append(
                f"  {left.count} pair(s) of atoms{per} closer than `dodo validate` allows, "
                f"{cleared}: {', '.join(where)}. The closest is {pair.separation:.2f} A "
                f"against a limit of {pair.limit:.2f}, {holder.residue_label(pair.residue_a)} "
                f"{pair.atom_a} and {holder.residue_label(pair.residue_b)} {pair.atom_b}{which}"
            )
        elif self.n_peptide_bonds:
            # Said only of models that were measured: the contacts are counted where the
            # peptide bonds are, on each frame as built.
            lines.append(f"  no pair of atoms{per} closer than `dodo validate` allows")
        if self.n_cis_units:
            cis_line = (
                f"  {self.n_cis_units} peptide unit(s) built cis{per}: their alpha carbons are "
                f"closer than 3.30 A, too close for a trans peptide"
            )
            if found.n_built_cis:
                cis_line += (
                    f"; {found.n_built_cis_real} at the spacing of a real cis peptide and "
                    f"{found.n_built_cis_fallback} cis only for want of anything that fits; "
                    f"{found.n_built_cis_before_proline} "
                    f"({found.fraction_built_cis_before_proline:.0%}) precede a proline, as 8 in "
                    f"10 real cis peptides do"
                )
            lines.append(cis_line)
        if found.n_angles_outside:
            low_angle, high_angle = n_ca_c_window()
            angle_line = (
                f"  {found.n_angles_outside} of {found.n_angles} residue(s){per} have N-CA-C "
                f"outside {low_angle:.0f}-{high_angle:.0f} degrees; at {found.n_angles_forced} of "
                f"them the alpha carbons allow nothing else"
            )
            if (
                self.adjustment.level == ADJUST_REPAIR
                and found.n_angles_outside > UNSPANNED_WORTH_SAYING * found.n_angles
            ):
                # MEASURED, the share of residues outside at 'repair' and at 'strict': 27.5%
                # and 6.9% on 20 frames of a diffusion model, 10.7% and 5.1% on 20 of a
                # coarse-grained simulation.
                angle_line += (
                    ". That is more than a tenth: adjust_ca='strict' moves the alpha carbons "
                    "further, into the spacings and angles real structures keep to, and "
                    "leaves fewer"
                )
            lines.append(angle_line)
        if found.probably_mirrored:
            lines.append(
                f"  {found.fraction_phi_positive:.1%} of the {found.n_phi} non-glycine residues "
                f"on sound links came out with a positive phi, where a protein has under 4%: "
                f"this trace is probably a mirror image, or comes from a model with no handedness"
            )
        if not self.refined:
            lines.append("  refinement was skipped (refine=False)")
        lines += [f"  note: {n}" for n in [*self.trace.notes, *self.notes]]
        return "\n".join(lines)

    def write(
        self,
        path: str | Path,
        *,
        topology_path: str | Path | None = None,
        conect: bool = True,
        precision: float = 1000.0,
    ) -> list[Path]:
        """Write the models, choosing the format from the extension.

        ``.pdb``/``.cif``/``.mmcif`` go through :func:`~dodo.io.write_structure`: a run over a
        single structure writes a single structure, and a run over an ensemble -- a trajectory or
        a multi-model file -- writes one ``MODEL`` per frame however many frames there were, so a
        one-frame selection from an ensemble still reads as an ensemble. ``.xtc`` goes through
        :func:`~dodo.io.xtc.write_xtc` with the input trajectory's times, steps and cells when
        there was one, plus a companion topology PDB --
        by default the ``.xtc`` path with a ``.pdb`` suffix -- because an XTC without one cannot
        be opened by anything.

        Parameters
        ----------
        path
            Destination file.
        topology_path
            Where to write the topology beside an ``.xtc``. Refused, rather than ignored, for
            any other format.
        conect
            Emit CONECT records in PDB output (and the ``.xtc`` topology), and ``_struct_conn``
            in mmCIF. The bonds recorded are the ones that were built -- consecutive residues
            of one segment (:attr:`CATrace.bonded_to_next`) -- not the ones a distance test
            finds in the first model: a virtual bond stretched in that one model is still a
            bond in the file.
        precision
            XTC quantisation; see :func:`~dodo.io.xtc.write_xtc`.

        Returns
        -------
        list[Path]
            Every file written.

        Notes
        -----
        Anything the writer had to decide for itself -- a chain id renamed to fit the format,
        a blank one given an id -- is added to :attr:`notes`, so it is in :meth:`summary` from
        then on and a caller can show it. Compare :attr:`notes` before and after to find what
        this call added.

        Raises
        ------
        ~dodo.exceptions.InvalidParameterError
            If the output or the topology would overwrite the input structure or trajectory, if
            a topology is asked for beside a non-XTC output, or if the output is a gzipped XTC
            name. See :func:`check_output_paths`.
        """
        target, topology = check_output_paths(
            path,
            topology_path=topology_path,
            structure=self.source,
            trajectory=None if self.trajectory is None else self.trajectory.source,
        )
        _require_known_formats(target, topology)
        known = {note for model in self.models for note in model.notes}
        try:
            return self._write(target, topology, conect=conect, precision=precision)
        finally:
            # WHAT THE WRITER HAD TO DECIDE -- a chain id that does not fit PDB's one column, a
            # blank one given a number -- it records on the models it wrote, and a caller holding
            # the report used never to hear of it: the file simply came out with other chain
            # ids than the input had. Each such note is put on the report, once.
            for model in self.models:
                for note in model.notes:
                    if note not in known and note not in self.notes:
                        self.notes.append(note)

    def _write(
        self, target: Path, topology: Path | None, *, conect: bool, precision: float
    ) -> list[Path]:
        """Write to paths :func:`check_output_paths` has passed; see :meth:`write`."""
        if topology is not None:
            from ..io import write_structure
            from ..io.xtc import validate_precision, write_xtc

            # NEITHER FILE WITHOUT THE OTHER. A trajectory with no topology cannot be opened by
            # anything, and the topology is the one of the two that can be refused for what it
            # holds -- a PDB's coordinate columns stop at 9999.999 A. So everything that can
            # refuse is tried first, the topology is written before the trajectory, and it is
            # taken away again should the trajectory then fail. MEASURED before: a 2,000-frame
            # trajectory left on disk beside a topology that was never written.
            validate_precision(precision)
            _refuse_what_pdb_cannot_hold(
                self.models[0].xyz,
                self.models[0],
                topology,
                what="atom",
                consequence=(
                    f"so the topology {topology} cannot be written as PDB, and the trajectory "
                    f"{target} was not written without it"
                ),
                remedy=_MMCIF_TOPOLOGY_REMEDY,
            )
            write_structure(
                self.models[0], topology, conect=conect, bonded_to_next=self.trace.bonded_to_next
            )
            try:
                if self.trajectory is not None:
                    write_xtc(
                        self.models,
                        target,
                        time=self.trajectory.time,
                        step=self.trajectory.step,
                        box=self.trajectory.box,
                        precision=precision,
                    )
                else:
                    write_xtc(self.models, target, precision=precision)
            except BaseException:
                if topology.is_file() and not topology.is_symlink():
                    topology.unlink()
                raise
            return [target, topology]

        from ..io import write_structure

        payload: Structure | list[Structure] = self.models if self.ensemble else self.models[0]
        write_structure(payload, target, conect=conect, bonded_to_next=self.trace.bonded_to_next)
        return [target]


def _bond_statistics(
    trace: CATrace,
) -> tuple[float, float, int, int]:
    """Return min and max CA-CA over the bonds built across, and how many a peptide cannot span."""
    coords = trace.reference.xyz[None] if trace.ca_frames is None else trace.ca_frames
    pieces: list[np.ndarray] = []
    for segment in trace.segments:
        if segment.built:
            run = coords[:, segment.start : segment.stop, :]
            pieces.append(np.linalg.norm(np.diff(run, axis=1), axis=2).ravel())
    if not pieces:
        return float("nan"), float("nan"), 0, 0
    lengths = np.concatenate(pieces)
    return (
        float(lengths.min()),
        float(lengths.max()),
        int(np.count_nonzero(lengths > PEPTIDE_REACH)),
        int(np.count_nonzero(lengths < SHORTEST_PEPTIDE_CA_CA)),
    )


def rebuild_backbone(
    structure: str | Path | Structure,
    *,
    trajectory: str | Path | None = None,
    frames: FrameSelection | str = None,
    refine: bool = True,
    adjust_ca: str = ADJUST_REPAIR,
    break_distance: float | None = DEFAULT_BREAK_DISTANCE,
    ignore_numbering: bool = False,
    workers: int | None = None,
    progress: bool | None = None,
    output: str | Path | None = None,
    topology_path: str | Path | None = None,
) -> CATraceReport:
    """Read an alpha-carbon model or ensemble, build its backbone, and return it ready to write.

    Parameters
    ----------
    structure
        Path to a PDB or mmCIF file (gzip fine), or a :class:`~dodo.structure.Structure`. Only
        the alpha carbons are used; anything else the file holds is discarded and counted. A
        multi-model file is an ensemble: every model is built (see
        :func:`~dodo.io.ensemble.read_ensemble`). With a trajectory the file is the topology
        instead: its first model names the atoms, and no model of it is built on.
    trajectory
        A GROMACS ``.xtc`` file over the same atoms. One model is built per frame. Requires
        `xtclib <https://github.com/holehouse-lab/xtclib>`_. The structure file is read with its
        hydrogens kept, so an all-atom topology's count matches an all-atom trajectory's.
    frames
        Which frames to build -- of the trajectory when there is one, of the file's models
        otherwise: a slice, a sequence of 0-based indices, the command line's ``START:STOP[:STEP]``
        or ``0,5,17`` text, or ``None`` for all. See :data:`dodo.io.xtc.FrameSelection`.
    refine
        Refine bond angles, dihedrals and steric clashes after placement. On by default; it is
        what the pipeline does, and it improves every measured criterion at once.
    adjust_ca
        Whether alpha carbons are moved before the backbone is built on them
        (:mod:`dodo.construct.ca_adjust`):

        * ``"repair"``, the default, moves only the ones NO backbone can be built on -- bonded
          neighbours a distance apart that no peptide spans, an angle between two virtual bonds
          that leaves N-CA-C no sound value, two unbonded alpha carbons closer than
          :data:`~dodo.constants.CA_CLASH_DISTANCE` -- each by the least that makes one
          possible. A trace with none of those is not touched: MEASURED, a cryo-EM structure
          of 7,781 residues comes back bit for bit, while a coarse-grained simulation whose
          virtual bonds scatter round 3.8 A goes from one peptide bond in seven outside what
          ``dodo validate`` accepts to none, for a root-mean-square movement of 0.07 A.
        * ``"strict"`` also brings every spacing and every angle into the range real structures
          keep to. For the output of a generative model, where buildable is not yet
          protein-like; it moves real structures a little, which is why it is not the default.
        * ``"off"`` moves nothing: every alpha carbon is written exactly where it was given,
          and what cannot be built on is built on anyway and reported.

        What moved, and how far, is on the report (:attr:`CATraceReport.adjustment`) and in its
        summary. Segments are decided before anything moves, so a pair further apart than
        ``break_distance`` in every frame is a break in the chain and is not pulled together.
    break_distance
        Consecutive alpha carbons further apart than this in every frame are not bonded and the
        chain is cut between them. Default :data:`DEFAULT_BREAK_DISTANCE`; ``None`` never cuts on
        distance.
    ignore_numbering
        Bond consecutive residues even where their numbering is not consecutive.
    workers
        Processes to build frames in. ``None`` decides from what this trace costs. With
        refinement and more than one frame, a piece of the first frame is built and timed
        first: if the whole job at that rate would take more than a couple of seconds, every
        frame goes to one process per CPU. Otherwise the first frame is built here and timed,
        and the rest go to a pool only if they would take that long (:func:`choose_workers`).
        ``1`` builds everything in this process. Frames are independent, so the result is the
        same whatever the count.

        Where worker processes cannot be had, the frames are built in this process instead and
        :attr:`CATraceReport.notes` says why; :attr:`CATraceReport.workers` is then 1. That
        covers a call made inside a ``multiprocessing.Pool`` worker (daemonic processes may not
        have children) and a script that calls this without an ``if __name__ == "__main__":``
        guard. An explicit ``workers`` above 1 that could not be honoured also raises a
        ``RuntimeWarning``; it is never an error, because the count changes the time taken and
        nothing else.
    progress
        Show a progress bar: ``True``, ``False``, or ``None`` to show one on an interactive
        terminal only.
    output, topology_path
        Where the result is going to be written, if that is already known: the ``path`` and
        ``topology_path`` that will be given to :meth:`CATraceReport.write`. Nothing is written
        here. They are named so that what would refuse the write refuses the BUILD instead --
        the paths before anything is read (:func:`check_output_paths`), and coordinates a PDB
        file cannot hold as soon as the alpha carbons are known, which is before anything is
        built. Without them the same refusals come from ``write``, after the build.

    Returns
    -------
    CATraceReport
        The models and everything decided on the way; :meth:`CATraceReport.write` saves them.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If an argument is not of a kind it may be -- ``structure`` anything but a path or a
        Structure, ``frames`` a bare number, a float or a mask
        (:func:`dodo.io.xtc.check_frame_selection`), ``adjust_ca`` not one of
        :data:`~dodo.construct.ca_adjust.ADJUST_LEVELS`, ``break_distance`` not a positive
        number, ``workers`` not a whole number of at least 1 -- each refused before anything is
        read.
        Also if ``frames`` is given for a
        :class:`~dodo.structure.Structure` without a trajectory (an object is one model), or
        names a frame or model that does not exist; and, with ``output``, whatever
        :func:`check_output_paths` refuses, or an extension that names no format DODO writes.
    ~dodo.exceptions.BuildError
        If nothing at all could be built.
    ~dodo.exceptions.GeometryError
        If two bonded alpha carbons are at the same position in some frame. Found before
        anything is built, and the message names the frame -- as ``frames`` counts it -- and the
        residues (:func:`prepare_ca_trace`).
    ~dodo.exceptions.StructureFileError
        If a file cannot be read, or the trajectory's atom count matches nothing; or, with
        ``output``, if an alpha carbon lies outside the coordinates a PDB file can hold
        (-999.999 to 9999.999 A) and ``output`` -- or the topology beside an ``.xtc`` -- is PDB.
    ~dodo.exceptions.MissingDependencyError
        If a trajectory is given and xtclib is not installed.

    Notes
    -----
    All the frames are built or none is returned. An error raised while one frame is being
    built -- here or in a worker process -- stops the run and leaves as the type it was raised
    as, with the frame named in front of its message; the frames built before it are discarded
    and nothing has been written. Build the rest by leaving that frame out of ``frames``.

    A worker process that *dies* -- killed for memory, crashed in compiled code -- is another
    matter, because no frame raised anything. The frames finished by then are kept and the rest
    are built again in new workers, with a ``RuntimeWarning`` and a note on the report; the
    frames that were under way are built one to a worker, and if the worker building one of them
    alone dies as well, the run ends in a :class:`~dodo.exceptions.BuildError` naming that
    frame. Such a frame is never tried in the calling process, which it would take down too.
    """
    _leave_if_rerun_in_a_starting_worker()
    from ..io.xtc import check_frame_selection
    from .backbone_refine import NUMPY_PATH_COST
    from .pipeline import _progress_bar

    # EVERY ARGUMENT IS CHECKED BEFORE ANYTHING IS READ, so a wrong one is refused in
    # milliseconds and in terms of the argument. Several used to surface from wherever they
    # were first used: frames=2 as "'int' object is not iterable", break_distance="4" as a numpy
    # ufunc error, a list of Structures as "expected str, bytes or os.PathLike object".
    if not isinstance(structure, (str, os.PathLike, Structure)):
        several = isinstance(structure, (list, tuple)) and any(
            isinstance(member, Structure) for member in structure
        )
        raise InvalidParameterError(
            f"structure must be the path of a PDB or mmCIF file, or a Structure; got an "
            f"object of type {type(structure).__name__}."
            + (
                " Several models are given as one multi-model file (dodo.io.write_structure "
                "writes one from a list of Structures), or as a structure with trajectory=."
                if several
                else ""
            )
        )
    if trajectory is not None and not isinstance(trajectory, (str, os.PathLike)):
        raise InvalidParameterError(
            f"trajectory must be the path of an .xtc file, or None; got an object of type "
            f"{type(trajectory).__name__}."
        )
    if isinstance(structure, Structure) and trajectory is None and frames is not None:
        raise InvalidParameterError(
            "frames selects the frames of a trajectory or the models of a file; a Structure "
            "object is a single model, so there is nothing to select from."
        )
    frames = check_frame_selection(frames)
    adjust_ca = check_adjust_level(adjust_ca)
    _check_break_distance(break_distance)
    choose_workers(workers, n_frames=1)
    destination: tuple[Path, Path | None] | None = None
    if output is not None:
        destination = check_output_paths(
            output,
            topology_path=topology_path,
            structure=None if isinstance(structure, Structure) else structure,
            trajectory=trajectory,
        )
        _require_known_formats(*destination)
    elif topology_path is not None:
        raise InvalidParameterError(
            "topology_path says where the topology beside an .xtc output will go, so it needs "
            "output= as well; neither is written here, both only let a write that would be "
            "refused be refused before the build."
        )

    source: Path | None = None
    frame_indices: tuple[int, ...] = (0,)
    model_numbers: tuple[int, ...] = ()
    n_models_in_file: int | None = None
    file_frames: np.ndarray | None = None
    xtc: XTCTrajectory | None = None
    build_events: list[str] = []
    tracker = _progress_bar(progress)
    try:
        if isinstance(structure, Structure):
            topology = structure
            n_models_in_file = None
        elif trajectory is not None:
            from ..io.ensemble import read_ensemble

            source = Path(structure)
            tracker.stage(f"reading {source.name}", unit="records")
            # The file is the topology only, so its first model is enough -- read through the
            # ensemble reader so that a multi-frame file, however it delimits its frames, yields
            # one frame's atoms rather than all of them concatenated. Hydrogens are kept: the
            # trajectory's frames hold every atom the file holds, and the counts have to match.
            first_model = read_ensemble(
                source, frames=[0], keep_hydrogens=True, on_progress=tracker.batched(20_000)
            )
            topology = first_model.topology
            if first_model.n_models > 1:
                topology.notes.append(
                    f"{source.name} holds {first_model.n_models} models; the first supplied the "
                    f"atoms and the trajectory supplied every frame built."
                )
        else:
            from ..io.ensemble import read_ensemble

            source = Path(structure)
            tracker.stage(f"reading {source.name}", unit="records")
            ensemble = read_ensemble(source, frames=frames, on_progress=tracker.batched(20_000))
            topology = ensemble.topology
            n_models_in_file = ensemble.n_models
            # A selection may repeat the one model (for example frames=[0, 0]).  Preserve every
            # requested frame even though the file itself contains only one distinct model.
            if ensemble.n_models > 1 or ensemble.n_frames > 1:
                file_frames = ensemble.xyz
                frame_indices = ensemble.frame_indices
                model_numbers = ensemble.model_numbers
            topology.notes.extend(ensemble.notes)

        if trajectory is not None:
            from ..io.xtc import read_xtc

            tracker.stage(f"reading {Path(trajectory).name}", unit="frames")
            xtc = read_xtc(trajectory, frames=frames)
            tracker.advance(xtc.n_frames)
            frame_indices = tuple(int(i) for i in xtc.frame_indices)

        # What each frame is called if it has to be named in an error: the way whoever chose the
        # frames counts them. A trajectory's frames are counted from 0, as frames= counts them;
        # a file's models have the file's own numbers, and the frames= index is given beside it.
        frame_labels: list[str] | None = None
        if xtc is not None:
            name = Path(trajectory or "").name
            frame_labels = [f"frame {index} of {name} (counting from 0)" for index in frame_indices]
        elif file_frames is not None and source is not None:
            frame_labels = [
                f"model {number} of {source.name} (index {index} for frames=)"
                for number, index in zip(model_numbers, frame_indices, strict=True)
            ]
        trace = prepare_ca_trace(
            topology,
            frames=xtc.xyz if xtc is not None else file_frames,
            break_distance=break_distance,
            ignore_numbering=ignore_numbering,
            frame_labels=frame_labels,
        )
        if destination is not None:
            # The alpha carbons are written where they stand, so one outside PDB's columns is a
            # file that cannot be written whatever is built around it. A topology beside an
            # .xtc holds the first model only; a file of models holds them all.
            target, topology_target = destination
            coordinates = trace.reference.xyz[None] if trace.ca_frames is None else trace.ca_frames
            if topology_target is not None:
                _refuse_what_pdb_cannot_hold(
                    coordinates[:1],
                    trace.reference,
                    topology_target,
                    what="alpha carbon",
                    consequence=(
                        f"so the topology {topology_target} cannot be written as PDB, and "
                        f"{target} would be a trajectory with no topology. Nothing was built"
                    ),
                    remedy=_MMCIF_TOPOLOGY_REMEDY,
                    frame_labels=frame_labels,
                )
            else:
                _refuse_what_pdb_cannot_hold(
                    coordinates,
                    trace.reference,
                    target,
                    what="alpha carbon",
                    consequence=f"so {target} cannot be written as PDB. Nothing was built",
                    remedy=(
                        "Write to an mmCIF name instead (NAME.cif), which has no such limit, "
                        "or translate the coordinates toward the origin."
                    ),
                    frame_labels=frame_labels,
                )
        buildable = sum(s.n_residues for s in trace.segments if s.built)
        tracker.stage("placing backbone", total=buildable * trace.n_frames, unit="residues")
        models, used, outcomes = _build_frames(
            trace,
            refine=refine,
            adjust_ca=adjust_ca,
            workers=workers,
            advance=tracker.advance,
            events=build_events,
            frame_labels=frame_labels,
        )
    finally:
        tracker.close()

    shortest, longest, n_long, n_short = _bond_statistics(trace)
    built_bonds = [o for o in outcomes if o.n_bonds]
    # The reader's own notes first: what it dropped, inferred or -- for a topology file with
    # several models -- ignored, so none of that is silent in the report.
    notes: list[str] = [*topology.notes, *build_events]
    # WHICH PATH REFINED. Read off what each frame's refinement reported, wherever it ran, rather
    # than off this process's view of the kernel: a segment can fall back on its own (too crowded
    # for the kernel's tables) with the kernel imported and working, and a worker process has its
    # own import to succeed or fail. The two paths run the same algorithm and agree to rounding --
    # MEASURED within 8.5e-14 A over 20 all-atom frames -- so this is about time, and about a
    # user being able to see why a run was slow.
    n_refined = sum(o.n_refined for o in outcomes)
    n_import = sum(o.n_import_fallbacks for o in outcomes)
    n_cap = sum(o.n_cap_fallbacks for o in outcomes)
    if n_import:
        reason = _kernel_unavailable_reason()
        if reason is None:
            # Not this process's failure, so a worker's: the refinement's own words for it.
            said = next(o.import_reason for o in outcomes if o.import_reason is not None)
            reason = said.partition("(")[2].rstrip(")") or "in a worker process"
        notes.append(
            f"The compiled refinement kernel could not be imported ({reason}), so "
            f"{n_import} of {n_refined} segment refinement(s) ran on the pure-numpy path, which "
            f"is {NUMPY_PATH_COST}. It runs the same algorithm and agrees with the compiled path "
            f"to rounding; only the time differs."
        )
    if n_cap:
        frame, example = next(
            (index, o.cap_example) for index, o in enumerate(outcomes) if o.cap_example is not None
        )
        where = next(
            (str(s) for s in trace.segments if (s.start, s.stop) == (example[0], example[1])),
            f"residues {example[0]}-{example[1]}",
        )
        notes.append(
            f"{n_cap} of {n_refined} segment refinement(s) fell back to the pure-numpy path, "
            f"which is {NUMPY_PATH_COST}, because the segment is too crowded for the compiled "
            f"kernel: {example[2]} (first in model {frame + 1}, {where}). The result agrees with "
            f"the compiled path's to rounding; only the time differs."
        )
    n_unconverged = sum(o.n_unconverged for o in outcomes)
    if n_unconverged:
        notes.append(
            f"{n_unconverged} of {n_refined} segment refinement(s) stopped at the sweep limit "
            f"without converging."
        )
    adjustment = sum((o.adjustment for o in outcomes), CAAdjustment(level=adjust_ca))
    if adjustment.n_unconverged:
        notes.append(
            f"The alpha carbons of {adjustment.n_unconverged} of {adjustment.n_models} "
            f"model(s) could not all be brought to where a backbone can be built on them "
            f"(adjust_ca={adjust_ca!r}); they were built on as far as the adjustment got, and "
            f"what is still wrong with them is in the counts above."
        )
    if xtc is not None:
        notes.append(
            f"{xtc.n_frames} frame(s) of {Path(trajectory or '').name} built; the structure "
            f"file's own coordinates supplied the atoms, not a model."
        )
    return CATraceReport(
        models=models,
        trace=trace,
        frame_indices=frame_indices,
        trajectory=xtc,
        refined=refine,
        ca_ca_min=shortest,
        ca_ca_max=longest,
        n_long_bonds=n_long,
        n_short_bonds=n_short,
        source=source,
        notes=notes,
        model_numbers=model_numbers,
        n_models_in_file=n_models_in_file,
        ensemble=xtc is not None or file_frames is not None,
        workers=used,
        n_peptide_bonds=sum(o.n_bonds for o in outcomes),
        n_peptide_bonds_short=sum(o.n_short for o in outcomes),
        n_peptide_bonds_long=sum(o.n_long for o in outcomes),
        c_n_min=min((o.shortest for o in built_bonds), default=float("nan")),
        c_n_max=max((o.longest for o in built_bonds), default=float("nan")),
        n_cis_units=sum(o.n_cis for o in outcomes),
        n_refinements=n_refined,
        n_numpy_refinements=n_import + n_cap,
        n_unconverged=n_unconverged,
        diagnosis=sum((o.diagnosis for o in outcomes), TraceDiagnosis()),
        contacts=sum((o.contacts for o in outcomes), LeftoverContacts()),
        adjustment=adjustment,
        closest_contact_model=min(
            (
                (o.contacts.closest.separation, index)
                for index, o in enumerate(outcomes)
                if o.contacts.closest is not None
            ),
            default=(0.0, None),
        )[1],
    )
