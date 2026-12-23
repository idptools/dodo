"""End-to-end structure rebuilding: the layer that wires everything together.

Design notes worth knowing
--------------------------
**Anchors, including the outer ones.** A rebuilt region is closed onto the fixed residues on
either side of it. But constraining the *pseudo-angle* centred on an anchor also needs the
residue one step beyond it, because that angle is
``CA(anchor-1) - CA(anchor) - CA(first rebuilt)``. This function has the whole structure, so it
supplies those outer residues; a caller wiring the engine directly usually forgets, and the
engine then warns that 41% of such junctions fall outside the valid angle window.

**Models are independent conformers, and the folded domains do not move between them.**

**Failure is per-region and explicit.** A region that cannot be built is reported in
:attr:`RebuildReport.failures` with the reason, and its input coordinates are left in place.
Nothing is silently replaced with degenerate coordinates.
"""

from __future__ import annotations

import sys
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any, Final

import numpy as np

from ..constants import (
    ANCHOR_ALWAYS_EXEMPT_ATOMS,
    ANCHOR_EXEMPT_ATOMS,
    ANCHOR_EXEMPT_ATOMS_BY_RESIDUE,
    BACKBONE_ANGLE_OBSERVED_MAX,
    BACKBONE_ANGLE_OBSERVED_MIN,
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_CA_BOND_LENGTH,
    CA_CA_BOND_TOLERANCE,
    CA_CLASH_DISTANCE,
    DEFAULT_MODE,
    INTERFACE_CONTACT_RADIUS,
    INTERFACE_MIN_RESIDUE_PAIRS,
    MIN_IDR_LENGTH,
    N_CA_C_ANGLE,
    SHORT_REGION_TOLERANCE,
)
from ..engines.walk import END_TO_END_TOLERANCE_FRACTION, SelfAvoidingWalk, max_reach, min_reach
from ..exceptions import DodoError, GeometryError, InvalidParameterError
from ..regions.identify import RegionAssignment, Strategy, assign_regions
from ..structure import Chain, Domain, DomainKind, Span, Structure
from . import seams
from .assembly import Assembly, Interface, find_rigid_units, units_from_spec
from .dimensions import DimensionTarget, flush_prediction_cache, target_dimensions
from .place import (
    DomainPlacement,
    LinkerOutcome,
    UnitPlacement,
    reposition_folded_domains,
)
from .unmodelled import (
    InsertionReport,
    NumberingBreak,
    hold_observed_residues,
    insert_unmodelled_residues,
    kept_as_input,
    numbering_breaks,
    region_break,
    skipped_for_length,
)

if TYPE_CHECKING:
    from ..engines.base import IDRRequest, IDRResult
    from .ca_backbone import BackboneResult, LeftoverContacts, SeamStrain

__all__ = [
    "RebuildReport",
    "RegionOutcome",
    "build_from_sequence",
    "rebuild",
]

#: ``units=`` name -> ``(lock_interfaces, lock_chains)``. See :func:`rebuild`.
#:
#: The two that matter are named after the kind of input they suit, because that is the actual
#: decision: whether the arrangement of the folded domains is a guess DODO may improve on, or a
#: measurement it must not touch.
#:
#: * ``predicted`` -- an AlphaFold model. Its inter-domain arrangement across a long linker is
#:   arbitrary, which is the premise DODO rests on, so linker-connected domains may move.
#:   Contacts ACROSS chains still lock, so a predicted complex stays a complex.
#: * ``experimental`` -- a crystal or cryo-EM structure. Everything the file models is a
#:   measurement, so nothing that arrived with coordinates moves or is rebuilt at all; the only
#:   residues built are the ones filled in from a reference sequence.
#: * ``chains`` -- every chain is one rigid body: its folded domains keep the arrangement the
#:   input gave them, but the regions identified as disordered are still rebuilt around them.
#: * ``none`` -- the low-level escape hatch: covalent rules only, which is what DODO did before
#:   rigid units existed.
#:
#: ``chains`` and ``experimental`` hold the SAME rigid units, which is why they share a row
#: below, and they are not the same mode. The table only says which folded domains move
#: together. ``experimental`` additionally re-tiles every chain (:func:`_prepare_unit_mode`,
#: :func:`~dodo.construct.unmodelled.hold_observed_residues`) so that every observed residue is
#: held and only inserted ones are regions at all; ``chains`` keeps the regions as identified.
#: Measured on dnmt3a, which has nothing missing: ``experimental`` rebuilds 0 of 0 regions and
#: returns the input unchanged, ``chains`` rebuilds 3 of 3 with every folded domain 0.000 A from
#: where it started. This comment used to call ``chains`` an alias of ``experimental``, which it
#: stopped being when ``experimental`` learned to hold observed residues.
_UNIT_MODES: dict[str, tuple[bool, bool]] = {
    "predicted": (True, False),
    "experimental": (True, True),
    "chains": (True, True),
    "none": (False, False),
}

#: Deviation from the requested end-to-end distance at which a built region is called out in
#: :meth:`RebuildReport.summary`, as a fraction.
#:
#: DERIVED, not chosen for roundness: half of
#: :data:`~dodo.engines.walk.END_TO_END_TOLERANCE_FRACTION`, i.e. the point at which a region has
#: spent more than half the allowance the walk gives it.
#:
#: Applied only to *steered* regions (see :attr:`RegionOutcome.steered`), which is what makes it
#: quiet: over dnmt3a, arf19 and p300 at seeds 0-11, the 60 steered regions land within 0.85% of
#: what was asked at the median, 1.62% at the 90th percentile and 1.98% at the worst (measured
#: on the whole region, pinned end residue included), so nothing is flagged on a healthy corpus
#: and this speaks up only if steering degrades. Scoring interior regions with it instead flagged
#: 7 of 7 -- none of them real, because an interior region is never steered at all.
_END_TO_END_NOTABLE_FRACTION: float = END_TO_END_TOLERANCE_FRACTION / 2.0


@dataclass(frozen=True, slots=True)
class RegionOutcome:
    """What happened to one region in one model."""

    model: int
    chain_id: str
    #: Residue span, in the 1-based inclusive numbering a user reads off a PDB file.
    residues: tuple[int, int]
    n_residues: int
    built: bool
    target: DimensionTarget | None = None
    achieved_end_to_end: float | None = None
    #: For a region with a free end: the target this model actually steered to. Equals
    #: ``target.end_to_end`` for a single model; for a multi-model run it is this model's own
    #: draw from the physical distribution, which is why it can differ substantially from the
    #: mean.
    #:
    #: For an interior region -- one with a fixed anchor at both ends -- the MEASURED separation
    #: of those two anchors, which is what dictates its span. Not the predicted distance: that
    #: stays on :attr:`target`, and the two differ whenever the anchors were not placed by the
    #: prediction (one rigid unit, an experimental structure, a placement that fell short).
    #: This field used to carry the prediction for a connecting IDR, and the report then called
    #: it the anchor separation: "77.7 A apart" for anchors 21.7 A apart.
    #:
    #: Meaningful as a target only when :attr:`steered` is true. See that attribute.
    requested_end_to_end: float | None = None
    #: Whether this region's end-to-end distance was actually steered toward
    #: :attr:`requested_end_to_end`.
    #:
    #: False for an *interior* region -- one with a fixed anchor at both ends. Its span is
    #: dictated by where those anchors sit, so the engine neither samples a target for it nor
    #: checks one afterwards (``walk._conformer_defect`` gates that check on ``not plan.closes``,
    #: and ``walk.SelfAvoidingWalk.generate`` says the target is "used only for reporting: the
    #: anchors are already placed and they win").
    #:
    #: This flag exists because comparing the two numbers for such a region compares different
    #: quantities: :attr:`achieved_end_to_end` spans the region's own first and last residue,
    #: while :attr:`requested_end_to_end` is the separation of the anchors *outside* it. Those
    #: differ by the direction of the two terminal bonds, up to ``2 * CA_CA_BOND_LENGTH`` =
    #: 7.62 A, which is geometry rather than error -- measured on dnmt3a's 433-473 linker, an
    #: anchor separation constant at 47.62 A across seeds against region spans of 43.80, 47.26
    #: and 52.16 A, every one of them a correct closure.
    #:
    #: Also False for a one-residue region, whatever its anchors: it has no end-to-end distance
    #: to steer. Scoring one reported "worst 100%" for a region that was built exactly.
    steered: bool = True
    reason: str | None = None
    #: Whether this region was left as the input drew it ON PURPOSE, for being shorter than the
    #: rebuild's ``min_length``. Not attempted, so not a failure of any kind: it is absent from
    #: :attr:`RebuildReport.failures` and cannot affect :attr:`RebuildReport.ok`.
    skipped: bool = False
    #: Anchors of this region (``"n_anchor"``, ``"c_anchor"``) whose junction pseudo-angle was
    #: not constrained while it was built, because there was no fixed residue beyond the anchor
    #: to measure it against. :attr:`reason` says why for each.
    unconstrained_junctions: tuple[str, ...] = ()
    #: Which ends of this region were PINNED (``"n_anchor"``, ``"c_anchor"``): its first or last
    #: alpha carbon placed where the folded residue it is bonded to dictates, rather than
    #: sampled. See :mod:`dodo.construct.seams`. Empty for a region with no folded neighbour,
    #: for an input with no backbone atoms to pin against, and for the rare region that could
    #: only be built with its pins given up -- which :attr:`reason` then says.
    pinned: tuple[str, ...] = ()
    #: Ends that COULD have been pinned -- the folded residue there has the atoms for it -- and
    #: were not, because the region could not be built that way. That seam is then wherever the
    #: walk left it, and :attr:`reason` says so.
    unpinned: tuple[str, ...] = ()
    #: Whether an atom of a pinned residue that its folded neighbour dictates -- its alpha
    #: carbon, and the N or the C and O that go with it -- sits inside its contact limit of an
    #: atom that was already in place, other than those of the neighbour it is bonded to. The
    #: pin is kept -- that is where the neighbour's own peptide plane puts the chain -- and
    #: :attr:`reason` names the atom and the distance.
    pin_contact: bool = False
    #: Whether this region could only be built once its anchors' backbone atoms were exempted
    #: from clash checking, so it may sit closer to them than the clash distance.
    relaxed_anchors: bool = False
    #: Whether this region sits closer than the clash distance to input coordinates that were
    #: kept, because a region built AFTER it failed and rebuilding this one against it did not
    #: succeed either. See :func:`_repair_forward_contacts`.
    #:
    #: Tracked as its own field rather than inferred from :attr:`reason` because
    #: :meth:`RebuildReport.summary` has to tell the two apart: filing this under the relaxed
    #: anchor heading states something false about the one thing the disclosure exists to say.
    unresolved_contact: bool = False

    @property
    def tolerated(self) -> bool:
        """True if this region was not rebuilt but that is acceptable, because it is short.

        A short disordered stretch left as AlphaFold drew it does not look wrong in a figure.
        It is the long regions that trail across the image as extended spaghetti, and those are
        what DODO exists to fix -- so under
        :data:`~dodo.constants.SHORT_REGION_TOLERANCE` residues a failure is reported and the run
        still succeeds. See :attr:`RebuildReport.ok`.

        A region skipped for length (:attr:`skipped`) is acceptable at ANY length: leaving it
        alone is what the caller asked for.
        """
        return not self.built and (self.skipped or self.n_residues < SHORT_REGION_TOLERANCE)

    def __str__(self) -> str:
        where = (
            f"model {self.model} chain {self.chain_id} "
            f"residues {self.residues[0]}-{self.residues[1]}"
        )
        if not self.built:
            label = "not rebuilt, left as-is" if self.tolerated else "NOT BUILT"
            return f"{where}: {label} ({self.reason})"
        detail = ""
        if self.achieved_end_to_end is not None:
            asked = self.requested_end_to_end
            if asked is None and self.target is not None:
                asked = self.target.end_to_end
            if asked is not None and self.steered:
                detail = f", end-to-end {self.achieved_end_to_end:.1f} A against {asked:.1f} A"
                if self.target is not None and abs(asked - self.target.end_to_end) > 0.5:
                    detail += f" (this model's draw; ensemble mean {self.target.end_to_end:.1f} A)"
            elif asked is not None and self.n_residues > 1:
                # Interior region: the anchors dictate the span, so name it as a span rather than
                # as a target that was or was not hit. The prediction is quoted beside it, under
                # its own name, because a large gap between the two is real information about
                # the input -- and because the two were once printed as one number.
                predicted = (
                    f"; predicted {self.target.end_to_end:.1f} A"
                    if self.target is not None and self.target.source != "geometric"
                    else ""
                )
                detail = (
                    f", end-to-end {self.achieved_end_to_end:.1f} A "
                    f"(set by its anchors, {asked:.1f} A apart{predicted})"
                )
        suffix = f" -- {self.reason}" if self.reason else ""
        return f"{where}: built{detail}{suffix}"


@dataclass(slots=True)
class RebuildReport:
    """Everything that happened during a rebuild.

    Returned alongside the models rather than printed, so a caller can act on it. The
    pre-rewrite code communicated exclusively through ``print()``, which meant a script could
    not tell whether a region had actually been rebuilt.
    """

    models: list[Structure] = field(default_factory=list)
    #: Build number (1-based) of each entry in :attr:`models`. File MODEL numbers are
    #: positional (1..len(models)), so whenever this is not simply 1..n_models -- a conformer
    #: failed in :func:`build_from_sequence`, or a model was dropped to keep the ensemble
    #: writable (see the note appended when that happens) -- this is the mapping back to the
    #: numbers used by :attr:`outcomes` and :meth:`summary`.
    model_numbers: list[int] = field(default_factory=list)
    assignments: list[RegionAssignment] = field(default_factory=list)
    outcomes: list[RegionOutcome] = field(default_factory=list)
    #: Where every folded domain ended up. Folded domains are moved as rigid bodies, never
    #: rebuilt, so this records position and orientation changes only.
    placements: list[DomainPlacement] = field(default_factory=list)
    #: The rigid units: which folded domains were held together, and whether each unit moved.
    #: A unit with more than one domain is what keeps a complex intact -- see
    #: :mod:`dodo.construct.assembly`.
    units: list[UnitPlacement] = field(default_factory=list)
    #: Every connecting IDR: what its dimensions predicted, and what the geometry gave it. A
    #: linker inside one rigid unit has its span dictated by the complex rather than set by
    #: DODO, and says so.
    linkers: list[LinkerOutcome] = field(default_factory=list)
    #: Every measured contact between two folded domains, locked or not. A contact DODO was
    #: prepared to break is exactly what a user of a complex needs to see.
    interfaces: list[Interface] = field(default_factory=list)
    #: What was filled in from a reference sequence, when one was supplied. ``None`` when the
    #: input was taken as complete.
    insertions: InsertionReport | None = None
    notes: list[str] = field(default_factory=list)
    #: Build numbers of models that were built and then left out of :attr:`models`, to keep the
    #: returned ensemble writable as one file (see the note appended when that happens). Their
    #: outcomes stay in :attr:`outcomes` as a record, but do not count against :attr:`ok`: the
    #: models a caller is handed are judged on what is in them.
    dropped_models: list[int] = field(default_factory=list)
    #: Seams whose peptide could not be built to real geometry when ``backbone=True``, one entry
    #: per model per seam, each naming what is off in its ``outside`` -- the C-N bond, either
    #: bond angle, omega or the O...N contact. Empty when no backbone was placed or every seam
    #: closed cleanly. Reported here rather than silently written: the summary counts them by
    #: measure. See :class:`~dodo.construct.ca_backbone.SeamStrain`.
    backbone_seams: list[SeamStrain] = field(default_factory=list)
    #: What the backbone pass left too close, by build number of the model (as in
    #: :attr:`model_numbers` and :attr:`outcomes`): the pairs of atoms, at least one of them in
    #: a rebuilt residue, that ``dodo validate`` reports in that model. Each value counts them,
    #: splits them by where they are and lists the deepest -- see
    #: :class:`~dodo.construct.ca_backbone.LeftoverContacts`, whose residue indices are
    #: positions in that model's structure -- and is falsy for a model with none. Empty when no
    #: backbone was placed. These do not count against :attr:`ok`: the model is complete, and
    #: most of them are forced by where the alpha carbons are (see :meth:`summary`, which gives
    #: them one line). :attr:`backbone_contacts_total` adds them up.
    backbone_contacts: dict[int, LeftoverContacts] = field(default_factory=dict)

    @property
    def backbone_contacts_total(self) -> LeftoverContacts:
        """:attr:`backbone_contacts` added up over the models that were returned.

        A model dropped from :attr:`models` is left out, as for :attr:`blocking_failures`. A
        pair in the sum does not say which model it is in; :attr:`backbone_contacts` does.
        """
        from .ca_backbone import LeftoverContacts

        total = LeftoverContacts()
        dropped = set(self.dropped_models)
        for model in sorted(self.backbone_contacts):
            if model not in dropped:
                total = total + self.backbone_contacts[model]
        return total

    @property
    def failures(self) -> list[RegionOutcome]:
        """Every region DODO tried to rebuild and could not. Their input coordinates were kept.

        Includes the short ones that :attr:`ok` tolerates -- use :attr:`blocking_failures` for
        the subset that makes a run unsuccessful. Does NOT include a region skipped for length
        (:attr:`skipped`): that one was never attempted, at the caller's request.
        """
        return [o for o in self.outcomes if not o.built and not o.skipped]

    @property
    def skipped(self) -> list[RegionOutcome]:
        """Regions left as the input drew them for being shorter than ``min_length``."""
        return [o for o in self.outcomes if o.skipped]

    @property
    def blocking_failures(self) -> list[RegionOutcome]:
        """Regions long enough that failing to rebuild them is a real failure.

        See :attr:`RegionOutcome.tolerated` for where the line is drawn and why. A failure in a
        model that was dropped from :attr:`models` is not counted -- see :attr:`dropped_models`.
        """
        dropped = set(self.dropped_models)
        return [o for o in self.failures if not o.tolerated and o.model not in dropped]

    @property
    def unresolved_contacts(self) -> list[RegionOutcome]:
        """Regions built closer than the clash distance to input coordinates that were kept.

        A region built before one that then failed, which could not be rebuilt clear of it --
        see :func:`_repair_forward_contacts`. These regions ARE built, so they are absent from
        :attr:`failures`; they are counted against :attr:`ok` all the same, because the contact
        is geometry DODO created rather than geometry it inherited. Dropped models are left out,
        as for :attr:`blocking_failures`.
        """
        dropped = set(self.dropped_models)
        return [
            o for o in self.outcomes if o.built and o.unresolved_contact and o.model not in dropped
        ]

    @property
    def tolerated_failures(self) -> list[RegionOutcome]:
        """Regions not rebuilt, but short enough that it does not matter for a figure."""
        return [o for o in self.failures if o.tolerated]

    @property
    def broken_inter_chain_contacts(self) -> list[Interface]:
        """Unlocked contacts between chains that a move may actually have broken.

        An unlocked contact is only at risk when one of its two domains was repositioned. With
        both left where the input had them it is exactly as it arrived, and saying it "may not
        have survived" -- which the summary did, on runs that moved nothing at all -- is untrue.
        """
        moved = {(p.chain_id, p.residues) for p in self.placements if p.moved}
        return [
            contact
            for contact in self.broken_interfaces
            if contact.inter_chain
            and (
                (contact.chain_a, contact.residues_a) in moved
                or (contact.chain_b, contact.residues_b) in moved
            )
        ]

    @property
    def n_built(self) -> int:
        """How many region-model pairs were successfully rebuilt."""
        return sum(1 for o in self.outcomes if o.built)

    @property
    def rigid_units(self) -> list[UnitPlacement]:
        """Units holding more than one folded domain: the ones that keep a complex together."""
        return [u for u in self.units if len(u.domains) > 1]

    @property
    def unbridgeable_linkers(self) -> list[LinkerOutcome]:
        """Connecting IDRs whose flanking domains are further apart than the chain can span.

        Counted against :attr:`ok`. This is the failure mode a complex introduces that a single
        chain does not: two folded domains held rigid by an interface can be further apart than
        the residues between them reach, and then no conformation exists. It is a property of
        the input and the locking decision, not of the build, so it is knowable before any
        region is attempted -- and reporting it as a generic build failure would hide that.
        """
        return [linker for linker in self.linkers if linker.unbridgeable]

    @property
    def broken_interfaces(self) -> list[Interface]:
        """Contacts between folded domains that were not locked, so may not have survived."""
        return [i for i in self.interfaces if not i.preserved]

    @property
    def ok(self) -> bool:
        """True if every region that matters was rebuilt.

        A region shorter than :data:`~dodo.constants.SHORT_REGION_TOLERANCE` residues that could
        not be rebuilt does NOT make this False. Such a region is reported, and left with its
        input coordinates, but a few residues of AlphaFold geometry do not spoil a figure --
        whereas a long extended region does, which is the whole reason DODO exists.

        A region built closer than the clash distance to input coordinates that were kept
        also makes this False -- see :attr:`unresolved_contacts`. That contact is impossible
        geometry DODO itself created, which is exactly what it is answerable for.

        This is what the CLI's exit status reflects.
        """
        return (
            not self.blocking_failures
            and not self.unresolved_contacts
            and not self.unbridgeable_linkers
            and not any(placement.clashing for placement in self.placements)
            and not any(unit.clashing for unit in self.units)
        )

    def summary(self) -> str:
        """Multi-line human-readable summary."""
        lines = [
            f"{len(self.models)} model(s), {self.n_built}/{len(self.outcomes)} "
            f"region-model pair(s) rebuilt"
        ]
        lines += [f"  {a.describe()}" for a in self.assignments]
        if self.rigid_units:
            lines.append(
                f"  {len(self.rigid_units)} rigid unit(s) hold more than one folded domain, so "
                f"those domains keep their relative positions exactly:"
            )
            lines += [f"    {u}" for u in self.rigid_units]
        moved = [p for p in self.placements if p.moved]
        if moved:
            lines.append(f"  {len(moved)} folded domain(s) repositioned:")
            lines += [f"    {p}" for p in moved]
        # A linker far off its target with nothing said about why reads as a failure to place
        # a domain. It is the opposite: the target was given up, on purpose, to keep two rigid
        # units from being built into each other.
        lengthened = [linker for linker in self.linkers if linker.lengthened]
        if lengthened:
            lines.append(
                f"  {len(lengthened)} linker(s) are longer than their target on purpose: a "
                f"rigid unit held by two or more linkers could not be placed clear of its "
                f"neighbours with them at their target lengths, so they were lengthened until "
                f"it could:"
            )
            lines += [f"    {linker}" for linker in lengthened]
        # A contact between folded domains that was measured and NOT locked is geometry DODO is
        # prepared to pull apart. On a single chain that is the whole point of step 3; across
        # chains it would take a complex apart, so it is surfaced either way and the user
        # decides.
        broken_inter_chain = self.broken_inter_chain_contacts
        if broken_inter_chain:
            lines.append(
                f"  {len(broken_inter_chain)} inter-chain contact(s) between folded domains "
                f"were below the locking threshold and may not have survived:"
            )
            lines += [f"    {i}" for i in broken_inter_chain]
        dictated = [linker for linker in self.linkers if linker.dictated]
        if dictated:
            lines.append(
                f"  {len(dictated)} linker span(s) dictated by the complex rather than set from "
                f"the prediction (both flanking domains are in one rigid unit):"
            )
            lines += [f"    {linker}" for linker in dictated]
        if self.unbridgeable_linkers:
            lines.append(
                f"  {len(self.unbridgeable_linkers)} linker(s) cannot be built at all: their "
                f"flanking domains are further apart than the residues between them reach:"
            )
            lines += [f"    {linker}" for linker in self.unbridgeable_linkers]
        if self.blocking_failures:
            lines.append(f"  {len(self.blocking_failures)} failure(s):")
            lines += [f"    {f}" for f in self.blocking_failures]
        if self.tolerated_failures:
            lines.append(
                f"  {len(self.tolerated_failures)} short region(s) left as-is, under the "
                f"{SHORT_REGION_TOLERANCE}-residue threshold where this is not treated as a "
                f"failure:"
            )
            lines += [f"    {f}" for f in self.tolerated_failures]
        if self.skipped:
            lines.append(
                f"  {len(self.skipped)} region(s) shorter than the minimum length were left as "
                f"the input had them, as requested:"
            )
            lines += [f"    {o}" for o in self.skipped]
        # Surface relaxed builds here too, not only on the individual outcome. A region built
        # against the relaxed anchor exemption may sit closer to its anchors' backbone than the
        # clash distance; that is a deliberate trade against leaving the region unbuilt, but it
        # has to be visible in the summary a CLI user actually reads.
        relaxed = [o for o in self.outcomes if o.built and o.relaxed_anchors]
        if relaxed:
            lines.append(
                f"  {len(relaxed)} region(s) needed a relaxed anchor exemption to be buildable:"
            )
            lines += [f"    {o}" for o in relaxed]
        # Seams. A pin is where a folded residue's own atoms put the next residue, so it is
        # kept even where something else is already too close; and a region that could only be
        # built with a pin given up has a seam nothing guarantees. Both are things the reader
        # of a summary should not have to find on the individual outcome.
        touching = [o for o in self.outcomes if o.built and o.pin_contact]
        if touching:
            lines.append(
                f"  {len(touching)} region(s) have an end residue pinned to the folded residue "
                f"beside it inside the contact distance of an atom already in place (the pin "
                f"is kept):"
            )
            lines += [f"    {o}" for o in touching]
        given_up = [o for o in self.outcomes if o.built and o.unpinned]
        if given_up:
            lines.append(
                f"  {len(given_up)} region(s) could not be built with an end residue pinned to "
                f"the folded residue beside it, so that seam is where the walk left it:"
            )
            lines += [f"    {o}" for o in given_up]
        # A created contact is not an exemption and must not be filed as one: this region was
        # built before a region that then failed, and could not be rebuilt clear of it.
        if self.unresolved_contacts:
            lines.append(
                f"  {len(self.unresolved_contacts)} region(s) DODO built sit closer than the "
                f"clash distance to input coordinates that were kept:"
            )
            lines += [f"    {o}" for o in self.unresolved_contacts]
        # End-to-end accuracy, on the same principle as the relaxed exemption above: the walk
        # accepts a region whose achieved end-to-end is within END_TO_END_TOLERANCE_FRACTION of
        # what was asked for, and that allowance is deliberate -- ALBATROSS itself is only good to
        # a few percent, and the analytical fallback far worse -- but a region that actually used
        # most of it is not the clean hit "3/3 rebuilt" implies. Measured over the corpus at
        # seeds 0-11, a steered region lands within 0.85% at the median and 1.98% at the worst
        # (see _END_TO_END_NOTABLE_FRACTION), so this stays quiet on a healthy run and speaks up
        # only if steering actually degrades.
        #
        # Restricted to steered regions on purpose. An interior region is not steered at all, and
        # its `requested` is the separation of the anchors OUTSIDE it, so the difference is the
        # direction of two terminal bonds rather than an error -- scoring those flagged 7 of 7
        # interior regions on the corpus and not one real miss. See `RegionOutcome.steered`.
        off_target = [
            o
            for o in self.outcomes
            if o.built
            and o.steered
            and o.achieved_end_to_end is not None
            and o.requested_end_to_end
            and abs(o.achieved_end_to_end - o.requested_end_to_end) / o.requested_end_to_end
            > _END_TO_END_NOTABLE_FRACTION
        ]
        if off_target:
            worst = max(
                abs(float(o.achieved_end_to_end or 0.0) - float(o.requested_end_to_end or 0.0))
                / float(o.requested_end_to_end or 1.0)
                for o in off_target
            )
            lines.append(
                f"  {len(off_target)} region(s) finished more than "
                f"{_END_TO_END_NOTABLE_FRACTION:.0%} from the requested end-to-end distance "
                f"(worst {worst:.1%}; up to {END_TO_END_TOLERANCE_FRACTION:.0%} is accepted):"
            )
            lines += [f"    {o}" for o in off_target]

        # Backbone seams that could not be built to real peptide geometry. Counted per distinct
        # boundary residue rather than per model, so a 10-model run of the same structure does
        # not read as ten times the seams -- and broken down by WHAT is off, because a seam can
        # be strained with its bond exact: its angles, its omega or its O...N contact are each
        # checked, and the bond length alone used to be all this said.
        if self.backbone_seams:
            lines += _seam_summary(self.backbone_seams)
        lines += _contact_summary(self)
        lines += [f"  note: {n}" for n in self.notes]
        return "\n".join(lines)


#: Two alpha carbons this close, in Angstroms, are what the backbone pass cannot build clear
#: of: the walk may leave non-neighbouring alpha carbons anywhere from
#: :data:`~dodo.constants.CA_CLASH_DISTANCE` apart, and between two that close no turn of the
#: peptide planes takes the atoms hung on them out of contact (the backbone owner's diagnosis:
#: thousands of restarts with every nearby unit free never cleared one). MEASURED on 70
#: default rebuilds of dnmt3a, arf19 and p300: of the 82 contacts left between rebuilt
#: residues that are not neighbours, 83% are between residues whose alpha carbons are within
#: this of each other (closest 3.20 A, median 3.35); the other 17% run up to 5.40 A.
_CROWDED_CA_SEPARATION: Final[float] = 3.7


def _contact_summary(report: RebuildReport) -> list[str]:
    """Return the ONE summary line for what the backbone pass left too close, or none.

    How many pairs of atoms ``dodo validate`` will report that touch a rebuilt residue, split
    the way :class:`~dodo.construct.ca_backbone.LeftoverContacts` splits them, the closest
    with its two atoms and its model, and -- where it is true of this run -- why they are
    there. One line however many there are: the pairs themselves are on
    :attr:`RebuildReport.backbone_contacts`.
    """
    total = report.backbone_contacts_total
    if not total:
        return []
    dropped = set(report.dropped_models)
    found = {
        model: contacts
        for model, contacts in report.backbone_contacts.items()
        if model not in dropped
    }
    structures = dict(zip(report.model_numbers, report.models, strict=False))

    # The closest pair, and the model it is in. Named from that model's own structure; a
    # report put together without one says the position in the chain instead.
    closest = ""
    nearest = [
        (contacts.closest.separation, model)
        for model, contacts in found.items()
        if contacts.closest is not None
    ]
    if nearest:
        _, model = min(nearest)
        pair = found[model].closest
        assert pair is not None
        structure = structures.get(model)

        def label(index: int) -> str:
            if structure is None:
                return f"residue index {index}"
            return structure.residue_label(index)

        closest = (
            f"; the closest is {label(pair.residue_a)} {pair.atom_a} and "
            f"{label(pair.residue_b)} {pair.atom_b}, {pair.separation:.2f} A apart where the "
            f"limit is {pair.limit:.2f} A (model {model})"
        )

    # Of the pairs between rebuilt residues that are not neighbours, how many are between
    # residues whose alpha carbons the walk left too close for any backbone to clear.
    apart = crowded = 0
    for number, contacts in found.items():
        placed = structures.get(number)
        if placed is None:
            continue
        ca = placed.ca_xyz
        for listed in contacts.listed:
            if listed.where == "apart":
                apart += 1
                gap = float(np.linalg.norm(ca[listed.residue_a] - ca[listed.residue_b]))
                crowded += gap <= _CROWDED_CA_SEPARATION
    why = ""
    if crowded:
        of = (
            f"the {total.between_others}"
            if apart == total.between_others
            else f"the {apart} deepest"
        )
        why = (
            f"; {crowded} of {of} between non-neighbours are between residues whose alpha "
            f"carbons the walk placed {CA_CLASH_DISTANCE:.1f}-{_CROWDED_CA_SEPARATION:.1f} A "
            f"apart, where no turn of the peptide planes clears them"
        )
    in_models = sum(1 for contacts in found.values() if contacts)
    return [
        f"  {total.count} pair(s) of atoms were left closer than `dodo validate` allows by the "
        f"backbone pass, in {in_models} of {len(found)} model(s): {total.between_others} "
        f"between rebuilt residues that are not neighbours, {total.between_neighbours} between "
        f"neighbouring rebuilt residues, {total.against_fixed} against residues that were not "
        f"rebuilt{closest}{why}"
    ]


def _seam_summary(strained: Sequence[SeamStrain]) -> list[str]:
    """Summary lines for the backbone seams that are outside tolerance, by what is off."""

    def furthest(values: Sequence[float], ideal: float) -> float:
        """Return the finite value furthest from ``ideal``; NaN if there is none."""
        finite = [value for value in values if np.isfinite(value)]
        return max(finite, key=lambda value: abs(value - ideal)) if finite else float("nan")

    def worst(measure: str, seams_: Sequence[SeamStrain]) -> str:
        if measure == "C-N":
            length = furthest([s.bond_length for s in seams_], C_N_PEPTIDE_BOND_LENGTH)
            return f"worst {length:.2f} A against {C_N_PEPTIDE_BOND_LENGTH:.2f} A"
        if measure == "CA-C-N":
            angle = furthest([s.ca_c_n_angle for s in seams_], CA_C_N_ANGLE)
            return f"worst {angle:.0f} degrees against {CA_C_N_ANGLE:.1f}"
        if measure == "C-N-CA":
            angle = furthest([s.c_n_ca_angle for s in seams_], C_N_CA_ANGLE)
            return f"worst {angle:.0f} degrees against {C_N_CA_ANGLE:.1f}"
        if measure == "omega":
            # Furthest from trans is nearest zero, whichever its sign.
            twist = furthest([abs(s.omega) for s in seams_], 180.0)
            return f"worst {twist:.0f} degrees in magnitude, where 180 is trans"
        gaps = [s.o_n_distance for s in seams_ if np.isfinite(s.o_n_distance)]
        return f"closest {min(gaps) if gaps else float('nan'):.2f} A"

    known = ("C-N", "CA-C-N", "C-N-CA", "omega", "O...N")
    residues = {s.residue for s in strained}
    lines = [
        f"  {len(residues)} backbone seam(s), where a rebuilt region meets a residue that was "
        f"kept, could not be built to real peptide geometry:"
    ]
    for measure in known:
        affected = [s for s in strained if measure in s.outside]
        if affected:
            lines.append(
                f"    {measure} outside tolerance at {len({s.residue for s in affected})} "
                f"seam(s) ({worst(measure, affected)})"
            )
    # A seam reported with no measure named, or only one this does not know, is still a
    # strained seam: say so by its bond rather than stay silent about it.
    other = [s for s in strained if not set(s.outside) & set(known)]
    if other:
        unnamed = sorted({m for s in other for m in (s.outside or ("no measure named",))})
        lines.append(
            f"    {len({s.residue for s in other})} seam(s) reported for {', '.join(unnamed)} "
            f"(C-N bond {max(s.bond_length for s in other):.2f} A at the longest)"
        )
    return lines


def _drop_non_ca_from_rebuilt(structure: Structure) -> Structure:
    """Return a copy holding only alpha carbons in rebuilt regions, all atoms elsewhere.

    Rebuilt regions are CA-only. Their other atoms cannot be left in place: the region's alpha
    carbons have moved, and the rest have not, so every residue ends up split between two
    locations. Measured on p300, that split was ~93 A per residue -- the CA at its new position
    and N/C/O/side chain still on AlphaFold's original path. The writer then emits a CONECT
    record bonding N to CA across that gap, which renders as a long spurious straight line, and
    the orphaned atoms trail along the old path as disconnected dots. Both artefacts are visible
    in a viewer and neither is a rendering problem.

    This is what DODO produces at this stage: all atoms in folded domains, alpha carbons only in
    rebuilt regions. When ``backbone`` is on (the default) the next step places N, C and O back onto
    those residues; this strip has to run first so that placement is the only source of their
    backbone atoms.

    Loops inside folded domains count as rebuilt too, so they are stripped as well.
    """
    doomed = _doomed_atom_mask(structure)
    if not doomed.any():
        return structure
    return structure.select_atoms(~doomed)


def _doomed_atom_mask(structure: Structure) -> np.ndarray:
    """Atoms that :func:`_drop_non_ca_from_rebuilt` will delete: non-CA atoms of rebuilt regions.

    Factored out so that the two callers cannot drift apart, because they must agree. One
    deletes these atoms from the finished model; the other must not offer them to the engine as
    obstacles. When they disagreed, the engine spent its effort avoiding atoms that would not
    exist in the output -- 42-52% of the obstacle set on p300, measured per region.
    """
    doomed = np.zeros(structure.n_atoms, dtype=bool)
    not_ca = structure.atom_name != "CA"

    # Only regions DODO actually generated. A region whose build FAILED keeps its input
    # coordinates, so stripping it would destroy real side-chain data to no purpose and then
    # make the result look like DODO's work. Loops used to be stripped unconditionally, which
    # did exactly that.
    for domain in structure.domains:
        for span in domain.generated_spans():
            atoms = structure.atom_slice_for_residues(span.start, span.stop)
            doomed[atoms] = not_ca[atoms]
    return doomed


def _build_region(
    structure: Structure,
    *,
    span: Span,
    sequence: str,
    target: DimensionTarget | None,
    model: int,
    rng: np.random.Generator,
    engine: object,
    min_length: int,
    label: str,
    close_backbone_seams: bool = False,
    requested_override: float | None = None,
    domain: Domain | None = None,
    breaks: Sequence[NumberingBreak] | None = None,
    pending: Sequence[Span] = (),
    reserved: np.ndarray | None = None,
) -> RegionOutcome:
    """Build one region -- a loop, a connecting IDR or a terminal IDR -- and report the outcome.

    One function for all three because they differ only in what sets the target: a loop's span
    is dictated by the folded-domain geometry it bridges, while an IDR's comes from its predicted
    dimensions. Sharing the code means the anchor handling cannot drift between them, which is
    where the pre-rewrite version accumulated its junction defects.

    ``close_backbone_seams`` turns the seam pins on: see :func:`_build_anchored`. ``pending``
    names loops that will be rebuilt after this region, in this model, so that their stale input
    atoms are not offered as obstacles, and ``reserved`` is where the pins of regions still to
    be built will go, which this one must leave free: see :func:`_obstacles_for_span`.

    **Junctions with nothing beyond the anchor.** The engine warns when an anchor arrives
    without the residue beyond it, and :func:`rebuild` turns that warning into an error, because
    in the ordinary case the pipeline has that residue and a missing one is a regression. There
    are two cases where it genuinely does not exist, though, and this is where they are told
    apart (see :func:`_loose_junctions`): the anchor is the first or last residue of its chain,
    or the residue beyond it is an inserted placeholder nothing has built yet. For a region with
    such a junction the warning is expected, so its CATEGORY is silenced here -- and the check
    that keeps a regression loud moves to :func:`_walk`, which compares the junctions each
    request leaves open against the ones this function found, by name, before the engine is
    called. Nothing in either file depends on the wording of the warning.
    """
    loose = _loose_junctions(structure, span)
    arguments: dict[str, Any] = {
        "span": span,
        "sequence": sequence,
        "target": target,
        "model": model,
        "rng": rng,
        "engine": engine,
        "min_length": min_length,
        "label": label,
        "close_backbone_seams": close_backbone_seams,
        "requested_override": requested_override,
        "domain": domain,
        "breaks": breaks,
        "pending": pending,
        "reserved": reserved,
        "loose_junctions": loose,
    }
    if not loose:
        return _generate_region(structure, **arguments)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=_junction_warning())
        return _generate_region(structure, **arguments)


def _generate_region(
    structure: Structure,
    *,
    span: Span,
    sequence: str,
    target: DimensionTarget | None,
    model: int,
    rng: np.random.Generator,
    engine: object,
    min_length: int,
    label: str,
    close_backbone_seams: bool = False,
    requested_override: float | None = None,
    domain: Domain | None = None,
    breaks: Sequence[NumberingBreak] | None = None,
    pending: Sequence[Span] = (),
    reserved: np.ndarray | None = None,
    loose_junctions: Sequence[tuple[str, str]] = (),
) -> RegionOutcome:
    """Do the work of :func:`_build_region`, the entry point, which sets the warning policy."""
    from ..engines.base import IDRRequest

    chain = structure.chains[int(structure.chain_index[span.start])]
    residues = (
        int(structure.residue_number[span.start]),
        int(structure.residue_number[span.stop - 1]),
    )

    def outcome(**kwargs: object) -> RegionOutcome:
        return RegionOutcome(
            model=model,
            chain_id=chain.chain_id,
            residues=residues,
            n_residues=len(sequence),
            **kwargs,  # type: ignore[arg-type]
        )

    if skipped_for_length(structure, span, min_length):
        return outcome(
            built=False,
            skipped=True,
            reason=f"{label}: shorter than the {min_length}-residue minimum; left as-is",
        )
    broken = region_break(structure, span, breaks)
    if broken is not None:
        # Residues are missing from the middle of this region. It can only be generated as one
        # continuous chain, which would bond the two sides of the gap to each other -- so it is
        # not generated at all. A failure, not a skip: the caller asked for it to be rebuilt.
        return outcome(
            built=False,
            reason=(
                f"{label}: the chain is broken inside it, between residues {broken.before_id} "
                f"and {broken.after_id} ({broken.separation:.1f} A apart, with "
                f"{broken.n_missing} residue number(s) skipped), so residues are missing from "
                f"this file and the region cannot be built as one chain; left as-is. Supply "
                f"the full-length sequence (fasta= or sequences=) "
                f"to build the missing residues"
            ),
        )

    # Every alpha carbon once: Structure.ca_xyz rebuilds its index over the whole structure on
    # each access, and this function reads half a dozen of them.
    ca = structure.ca_xyz
    n_anchor_xyz = ca[span.n_anchor] if span.n_anchor is not None else None
    c_anchor_xyz = ca[span.c_anchor] if span.c_anchor is not None else None
    # What actually separates the two anchors, when there are two. That -- not any prediction --
    # is what dictates an interior region's span, and it is what the outcome reports.
    anchor_separation = (
        float(np.linalg.norm(c_anchor_xyz - n_anchor_xyz))
        if n_anchor_xyz is not None and c_anchor_xyz is not None
        else None
    )

    # A loop's target is simply the distance it has to bridge. Anything else would be a
    # constraint we invented rather than one the structure imposes.
    if target is None:
        if anchor_separation is None:
            return outcome(
                built=False,
                reason=f"{label}: needs two anchors but only has one; not a loop",
            )
        requested = anchor_separation
    else:
        requested = requested_override if requested_override is not None else target.end_to_end
    # The engine insists on a positive target, and a one-residue region has none: its two ends
    # are one atom. It is never steered or audited (the walk says so itself), so the number
    # handed over there is a placeholder and nothing more.
    engine_target = requested if requested > 0.0 else CA_CA_BOND_LENGTH
    mean_target = target.end_to_end if target is not None and target.end_to_end > 0.0 else None
    steered = anchor_separation is None and len(sequence) > 1

    if n_anchor_xyz is None and c_anchor_xyz is None:
        # A region with no anchors at all -- a fully disordered chain. Its generation and its
        # placement are one problem and are solved together: see _build_free_region.
        request = IDRRequest(
            sequence=sequence,
            n_residues=len(sequence),
            target_end_to_end=engine_target,
            # The ensemble mean, not this model's draw: see IDRRequest.ensemble_mean_end_to_end.
            ensemble_mean_end_to_end=mean_target,
            n_conformations=1,
        )
        result, placed_ca, failure = _build_free_region(
            structure,
            span=span,
            request=request,
            engine=engine,
            rng=rng,
            label=label,
            reserved=reserved,
        )
        if result is None or placed_ca is None:
            return outcome(built=False, reason=failure)
        built = _Built(coords=placed_ca)
    else:
        anchored, failure = _build_anchored(
            structure,
            span=span,
            sequence=sequence,
            ca=ca,
            engine=engine,
            rng=rng,
            label=label,
            # Only a region with a free end is steered to a distance of its own.
            region_target=requested if steered else None,
            engine_target=engine_target,
            mean_target=mean_target,
            pin_seams=close_backbone_seams,
            pending=pending,
            reserved=reserved,
            loose_junctions=loose_junctions,
        )
        if anchored is None:
            return outcome(built=False, reason=failure)
        built = anchored

    structure.set_ca_xyz(np.arange(span.start, span.stop), built.coords)
    if domain is not None:
        domain.rebuilt = True
        domain.placed = True

    reason: str | None = (
        "built against a relaxed anchor exemption: the anchors' backbone atoms had to be "
        "exempted from clash checking for this region to be buildable at all, so it may "
        "sit closer to them than the clash distance"
        if built.relaxed
        else None
    )
    for note in built.notes:
        reason = _join_reasons(reason, note)
    open_junctions = [(name, why) for name, why in loose_junctions if name not in built.pinned]
    for _name, why in open_junctions:
        reason = _join_reasons(reason, why)
    return outcome(
        built=True,
        target=target,
        # First to last alpha carbon of the WHOLE region, pinned residues included.
        achieved_end_to_end=float(np.linalg.norm(built.coords[-1] - built.coords[0])),
        # An interior region reports the separation of its anchors, which is what set its span;
        # a region with a free end reports the target it was steered to.
        requested_end_to_end=requested if anchor_separation is None else anchor_separation,
        steered=steered,
        relaxed_anchors=built.relaxed,
        unconstrained_junctions=tuple(name for name, _ in open_junctions),
        pinned=built.pinned,
        unpinned=built.unpinned,
        pin_contact=built.pin_contact,
        reason=reason,
    )


# ----------------------------------------------------------------------------------
# Seam pins
# ----------------------------------------------------------------------------------

#: Step, in degrees of the folded residue's phi, at which the C-side pin circle is enumerated.
#: 5 degrees is 72 candidates, each under 0.1 A from the next.
_C_PIN_STEP: Final[float] = 5.0

#: Finer step used when the pin must sit one virtual bond from a fixed point and nothing is
#: walked in between: 0.5 degrees moves the pin 0.009 A, a tenth of the bond tolerance.
_C_PIN_FINE_STEP: Final[float] = 0.5

#: How many different C-side pins one clash pass tries before that pass is given up.
#:
#: CHOICE. The walk already spends its own attempt budget on each pin, so a second and third
#: pin are for the case where the FIRST was the problem -- a closure the drawn pin made
#: awkward -- and not a way of retrying a region that cannot be built.
_C_PIN_DRAWS: Final[int] = 3

#: Residues one clash pass may spend walking onto C-side pins that turn out not to close, when
#: that is more than :data:`_C_PIN_DRAWS` pins' worth: a region with ``k`` residues between its
#: pins tries ``_C_PIN_WALK_BUDGET // k`` of them.
#:
#: Three pins is right for a long region, where a walk has room to reach any of them and each
#: failure costs hundreds of residues. It is too few for a SHORT one: with one or two residues
#: between the pins the closure is all but determined, and most points of the circle admit no
#: solution at all. MEASURED by cutting gaps of 3, 4 and 5 residues out of dnmt3a's folded
#: domain at 38 places and rebuilding each at two seeds (76 builds per length); built with
#: both ends pinned, and left unbuilt:
#:
#:     ============  ==========  ==========  ==========
#:     pins tried    3 residues  4 residues  5 residues
#:     ============  ==========  ==========  ==========
#:     3             55 / 10     62 / 4      76 / 0 (2 relaxed)
#:     8             60 / 9      62 / 4      76 / 0
#:     24            68 / 3      66 / 2      76 / 0
#:     72 (all)      68 / 3      72 / 0      76 / 0
#:     before pins   0 / 20      0 / 16      --
#:     ============  ==========  ==========  ==========
#:
#: CHOICE. 72 is every point of the circle for a single walked residue, and falls to the three
#: of :data:`_C_PIN_DRAWS` at 24 residues, so the extra tries go only where a try is cheap.
_C_PIN_WALK_BUDGET: Final[int] = 72

#: How close to its target, as a fraction of it, the engine is held on the first walk of a
#: pinned region with a free end.
#:
#: Such a region's target describes the whole region, pinned residue included, and the pinned
#: residue is the walk's anchor. The engine measures from that anchor
#: (:attr:`~dodo.engines.base.IDRRequest.end_to_end_from_anchor`), so the distance it steers is
#: the one the report states, and one call is enough. It used to steer only the residues it
#: placed itself, one bond short of the region; the pipeline measured the whole region after
#: each walk and redrew it, up to twelve times, until one came within this same 2%. A target
#: the walked residues could not reach by themselves was never met at all.
#:
#: MEASURED, two builds that differ in this file only; whole region against what was asked,
#: in percent of it, as median / 90th percentile / worst:
#:
#:     ============================================  ==================  ==================
#:     regions with a free end and a pin             redrawn (before)    one walk (now)
#:     ============================================  ==================  ==================
#:     108 tails of 2-60 residues cut from dnmt3a    0.93 / 2.00 / 4.77  0.76 / 1.76 / 1.96
#:     60 in dnmt3a, arf19, p300 at seeds 0-11       0.77 / 1.74 / 2.48  0.85 / 1.62 / 1.98
#:     480 in 300 human AlphaFold models             1.13 / 1.99 / 57.1  0.83 / 1.73 / 2.00
#:     ... of those, beyond 2% / 5% / 10%            47 / 7 / 2          0 / 0 / 0
#:     ... engine calls for them                     2181                480
#:     4 residues asked for 4.45 A, nothing in the
#:     way, 20 seeds: achieved                       4.67-7.37 A         4.36-4.53 A
#:     ============================================  ==================  ==================
#:
#: Held to 2%, the engine took 1.28 attempt rounds on average over 156 pinned tails: 89% of
#: them one round, the slowest 21, and none failed.
#:
#: CHOICE. 2% is what the redraw loop accepted, kept so that what changed is how the target is
#: met and not what counts as meeting it. It is tighter than the engine's own
#: :data:`~dodo.engines.walk.END_TO_END_TOLERANCE_FRACTION`, so it is asked of the FIRST walk
#: only.
#:
#: **A target that cannot be met costs accuracy, and nothing else.** The engine now ENFORCES
#: the whole region's target, where before it only aimed at it, and a walk that cannot meet a
#: target fails. So what is asked of the target is given up before clearance or the pin is
#: (:func:`_build_anchored`), on the same pin and against the same obstacles: first the
#: tightening -- one more walk at the engine's own tolerance -- and then the measure -- one
#: more, asked the old way, the target going to the residues the engine places itself. The
#: region then ends where the pinned bond leaves it, and the report says how far off that is.
#:
#: MEASURED, 2,375 pinned tails in 1,500 human AlphaFold models, while regions of four
#: residues were still predicted: 2,372 were built by the first walk and none by the second.
#: Three reached the third, and without it were left UNBUILT: tails of four residues whose
#: prediction, 2.9-3.1 A, was raised to the 3.2 A that
#: :func:`~dodo.engines.walk.min_reach` then gave for three bonds. That was the steric
#: distance. Three bonds held to the walk's angles cannot bring their ends closer than
#: ``3.81 * (1 - 2 cos 91)`` = 3.94 A, which is what ``min_reach`` says now
#: (with nothing in the way the engine builds 0 of 20 at a target of 3.2 A, 5 of 20 at 3.6 and
#: 20 of 20 at 4.0), and of 30,048 four-residue stretches of real chain in the test data 99%
#: are more than 4.69 A end to end (``dimensions._REAL_SHORT_SPANS``). A fourth case was a
#: four-residue tail asked for 4.45 A while hanging from a folded domain (AF-Q9UDX4-F1,
#: 397-400): over eight seeds it was within 10% at four and 75-99% over at four, pinned and
#: clear of everything at all eight. Giving up clearance or the pin instead brought all eight
#: within 10% -- three with relaxed clearance, one unpinned. The order chosen keeps the seam.
#:
#: None of those four reaches the fallback any more. A region of four residues is no longer
#: predicted (:data:`~dodo.construct.dimensions.MIN_PREDICTED_LENGTH`): each is asked for the
#: 9.20 A real disordered chains of four measure, and over eight seeds each is built by its
#: first walk, pinned, within 2%. The fallback stays for whatever target cannot be met next.
_PINNED_TARGET_ACCEPT_FRACTION: float = 0.02


#: Attempt rounds the engine is allowed on each fallback walk of a pinned region: every walk
#: after its first and before its last resort, both of which get the engine's whole budget.
#:
#: A region that cannot be built runs the whole order of fallbacks in :func:`_build_anchored`
#: -- ten walks for a region between two folded residues -- and before pins it ran two. At the
#: engine's 40 attempt rounds apiece that made a failure five times as expensive: mediator's
#: 148-residue linker, which fails at seed 0 whatever is tried, went from 1.6 s to 7.8 s.
#:
#: WHY a smaller budget rather than fewer walks. MEASURED over 315 rebuilds (nine structures,
#: seven modes, five seeds), nine regions failed their first walk. Every one died at the far
#: end of the region, closing onto the C-side pin (at residue 143 of 146, 53 of 56, 27-30 of
#: 37) or, once, at its very first residue, which costs nothing because the engine skips
#: rounds it can see are blocked. Four of the nine were rescued, all by the second or third
#: C-side pin -- so where a walk dies does not say which fallback is hopeless, and none can be
#: skipped on that evidence. What CAN be said is how long a walk that is going to succeed
#: takes: of 1,747 closures that succeeded in those rebuilds, 97.2% did so within 10 attempt
#: rounds and 99.4% within 20 (the slowest took 33).
#:
#:     ==========================  ========  ======  ================  ==================
#:     fallback budget             rescued   failed  mediator, seed 0  a failed long region
#:     ==========================  ========  ======  ================  ==================
#:     40 (the engine's)           4 of 9    5       8.4 s             9.6 first walks
#:     20                          4 of 9    5       5.0 s             5.4
#:     10                          3 of 9    6       3.1 s             3.2
#:     5                           3 of 9    6       2.7 s             2.1
#:     **20, last resort at 40**   4 of 9    5       5.1 s             5.8
#:     (before pins)               --        --      2.8 s             2.0
#:     ==========================  ========  ======  ================  ==================
#:
#: CHOICE. 20 is the smallest that keeps all four rescues. The last resort goes back to the
#: whole budget because it is the build every region got before pins, and held to 20 one of
#: 228 short gaps cut out of a folded domain was left unbuilt that it used to build. So a
#: region between two folded residues that fails costs at most 40 + 8 x 20 + 40 = 240 attempt
#: rounds, six walks' worth: three times the two walks it cost before pins. A region pinned
#: at one end costs less: 240 when the pin is the drawn one, 160 when it is the dictated one,
#: each counting the two extra walks of :data:`_PINNED_TARGET_ACCEPT_FRACTION`.
#:
#: A SHORT region tries more C-side pins (:data:`_C_PIN_WALK_BUDGET`), so the count of walks is
#: not what bounds it; the residues walked are. Its strict pass walks at most 72 residues per
#: attempt round whatever its length, and its relaxed pass is held to the first
#: :data:`_C_PIN_DRAWS` pins: retrying every pin relaxed was never seen to build anything (0
#: of 768 short gaps at the engine's budget, 0 of 228 at budgets of 10 and 20) and was half
#: of what a failing one cost. MEASURED on 3-residue gaps cut out of dnmt3a's folded domain,
#: the costliest one that cannot be built went from 0.43 s to 0.16 s.
_FALLBACK_ATTEMPTS: Final[int] = 20


def _on_a_budget(engine: object, attempts: int) -> object:
    """Return ``engine`` limited to ``attempts`` attempt rounds, if it has a larger budget.

    An engine without a ``max_attempts`` of its own, or with one already this small, is
    returned as it is.
    """
    from dataclasses import is_dataclass

    budget = getattr(engine, "max_attempts", None)
    if not isinstance(budget, int) or budget <= attempts or not is_dataclass(engine):
        return engine
    limited: object = replace(engine, max_attempts=attempts)  # type: ignore[type-var]
    return limited


def _held_to(engine: object, fraction: float) -> object:
    """Return ``engine`` held to ``fraction`` of an end-to-end target, if it is looser than that.

    An engine without a ``tolerance_fraction`` of its own, or with one already this tight, is
    returned as it is.
    """
    from dataclasses import is_dataclass

    tolerance = getattr(engine, "tolerance_fraction", None)
    if not isinstance(tolerance, float) or tolerance <= fraction or not is_dataclass(engine):
        return engine
    tighter: object = replace(engine, tolerance_fraction=fraction)  # type: ignore[type-var]
    return tighter


@lru_cache(maxsize=1)
def _pin_windows() -> tuple[tuple[float, float], tuple[float, float]]:
    """Windows for the angle a pinned residue's own backbone atom makes with the next CA.

    Returns ``(after_pin, before_pin)``, each ``(low, high)`` in degrees:

    * ``after_pin`` -- for a residue pinned AFTER a folded one, whose N is dictated: the angle
      ``N(pin) - CA(pin) - CA(next residue)``.
    * ``before_pin`` -- for a residue pinned BEFORE a folded one, whose C is dictated: the angle
      ``C(pin) - CA(pin) - CA(previous residue)``.

    Where they come from. Between two alpha carbons 3.81 A apart a trans peptide unit has one
    shape, so the carbonyl carbon of residue ``i`` sits at a fixed polar angle off the
    ``CA(i) -> CA(i+1)`` direction, and the nitrogen of residue ``i + 1`` at a fixed polar
    angle off ``CA(i+1) -> CA(i)``: ``backbone_refine._POLAR_C`` (20.41 degrees) and
    ``_POLAR_N`` (14.89). Only at that spacing: for any other the backbone stage flexes the
    unit's two bond angles, and those polar angles move with them. The unit in question here
    is the one between a pin and the residue the WALK places beside it, and every bond the
    walk makes is 3.81 A (3.2e-14 A off at most, measured over 10,108 of them), so the
    constants apply.

    With the pinned residue's N already placed, its C lies on a cone of half-angle
    ``_POLAR_C`` about the direction to the next alpha carbon, so its ``N-CA-C`` can be the
    ideal :data:`~dodo.constants.N_CA_C_ANGLE` (111 degrees) only if ``N - CA - CA(next)`` is
    within ``_POLAR_C`` of it: 90.6 to 131.4. Mirrored, with its C placed, its N lies on a cone
    of half-angle ``_POLAR_N`` about the direction to the previous alpha carbon: 96.1 to 125.9.

    Exact, not widened: outside the window no placement of the remaining atom gives 111, and
    exact because the walk's step is the spacing the constants were solved for. The
    walk agent measured on 600 proteome structures, seam residues with ``N-CA-C`` more than 20
    degrees from 111: N side 17.6% -> 4.1%, C side 28.5% -> 3.0%, with nothing unbuilt.
    """
    from .backbone_refine import _POLAR_C, _POLAR_N

    return (
        (N_CA_C_ANGLE - _POLAR_C, N_CA_C_ANGLE + _POLAR_C),
        (N_CA_C_ANGLE - _POLAR_N, N_CA_C_ANGLE + _POLAR_N),
    )


@dataclass(frozen=True, slots=True)
class _Built:
    """Alpha carbons for one whole region, and how they were arrived at."""

    #: ``(n_residues, 3)``, in sequence order, pinned residues included.
    coords: np.ndarray
    relaxed: bool = False
    pinned: tuple[str, ...] = ()
    unpinned: tuple[str, ...] = ()
    pin_contact: bool = False
    notes: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class _Seam:
    """What a region's folded neighbours offer by way of pins. Worked out once per build."""

    #: Where the residue before the region dictates the region's first alpha carbon, or None.
    n_pin: np.ndarray | None
    #: Where it dictates that residue's N, which goes with it.
    n_pin_n: np.ndarray | None
    #: Every position the residue after the region allows its last alpha carbon, or None.
    c_circle: seams.PreviousResidue | None
    #: The same circle, finely enumerated, for the cases with nothing to walk.
    c_fine: seams.PreviousResidue | None
    #: Phi ranges for the residue after the region: preferred first, then allowed. Empty when
    #: that residue has no carbonyl carbon in the input, so the circle's angle is not a phi.
    c_phi_tiers: tuple[tuple[tuple[float, float], ...], ...]
    #: Why a side that has an anchor could not be pinned, for the outcome.
    notes: tuple[str, ...]


def _backbone_atoms(structure: Structure, residue: int) -> dict[str, np.ndarray]:
    """N, CA, C and O of one residue, as far as the input has them."""
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    found: dict[str, np.ndarray] = {}
    for index in range(atoms.start, atoms.stop):
        name = str(structure.atom_name[index])
        if name in ("N", "CA", "C", "O") and name not in found:
            found[name] = structure.xyz[index]
    return found


def _seam(structure: Structure, span: Span, *, pin_seams: bool) -> _Seam:
    """Work out the pins a region's anchors offer. See :mod:`dodo.construct.seams`.

    A side is pinned when its anchor has the atoms that define the peptide plane: CA, C and O
    for the residue before the region, N and CA for the one after. An anchor that is an alpha
    carbon and nothing else -- a CA-only model -- has no plane, and is not a seam at all; an
    anchor with some backbone atoms but not those is a seam that cannot be pinned, and says so.
    """
    n_pin: np.ndarray | None = None
    n_pin_n: np.ndarray | None = None
    circle = fine = None
    tiers: tuple[tuple[tuple[float, float], ...], ...] = ()
    notes: list[str] = []
    if not pin_seams:
        return _Seam(None, None, None, None, (), ())

    if span.n_anchor is not None:
        atoms = _backbone_atoms(structure, span.n_anchor)
        if {"CA", "C", "O"} <= atoms.keys():
            try:
                dictated = seams.after_anchor(atoms["CA"], atoms["C"], atoms["O"])
                n_pin, n_pin_n = dictated.ca, dictated.n
            except GeometryError:
                notes.append(
                    "the carbonyl atoms of the residue before this region do not define a "
                    "peptide plane, so its first residue was not pinned to it"
                )
        elif len(atoms) > 1:
            missing = " and ".join(sorted({"C", "O"} - atoms.keys()))
            notes.append(
                f"the residue before this region has no backbone {missing} in the input, so "
                f"its first residue was not pinned to it"
            )
    if span.c_anchor is not None:
        atoms = _backbone_atoms(structure, span.c_anchor)
        if {"N", "CA"} <= atoms.keys():
            carbon = atoms.get("C")
            try:
                circle = seams.enumerate_circle(atoms["N"], atoms["CA"], carbon, step=_C_PIN_STEP)
                fine = seams.enumerate_circle(
                    atoms["N"], atoms["CA"], carbon, step=_C_PIN_FINE_STEP
                )
            except GeometryError:
                circle = fine = None
                notes.append(
                    "the backbone atoms of the residue after this region do not define an "
                    "axis, so its last residue was not pinned to it"
                )
            if carbon is not None:
                key = seams.phi_class(str(structure.residue_name[span.c_anchor]))
                tiers = (seams.PHI_PREFERRED[key], seams.PHI_ALLOWED[key])
        elif len(atoms) > 1:
            notes.append(
                "the residue after this region has no backbone N in the input, so its last "
                "residue was not pinned to it"
            )
    return _Seam(n_pin, n_pin_n, circle, fine, tiers, tuple(notes))


#: Atoms of a folded residue that each backbone atom of a rebuilt residue bonded to it is within
#: three bonds of, and so is never in contact with -- the validator's own exemption
#: (:data:`dodo.validate.clashes.EXCLUDE_WITHIN_BONDS`). Keyed by which anchor the folded
#: residue is, then by the rebuilt residue's atom, and counted along the backbone: the residue
#: AFTER an anchor has its N bonded to the anchor's C; the residue BEFORE one has its C bonded
#: to the anchor's N.
_SEAM_BONDED: Final[dict[str, dict[str, frozenset[str]]]] = {
    "n_anchor": {
        "N": frozenset({"C", "CA", "O", "N", "CB"}),
        "CA": frozenset({"C", "CA", "O"}),
        "C": frozenset({"C"}),
        "O": frozenset(),
    },
    "c_anchor": {
        "N": frozenset({"N"}),
        "CA": frozenset({"N", "CA"}),
        "C": frozenset({"N", "CA", "C", "CB"}),
        "O": frozenset({"N", "CA"}),
    },
}

#: The same for a proline after the rebuilt residue, whose ring puts CD one bond from its N.
_SEAM_BONDED_PROLINE: Final[dict[str, frozenset[str]]] = {
    "N": frozenset(),
    "CA": frozenset({"CD"}),
    "C": frozenset({"CD", "CG"}),
    "O": frozenset({"CD"}),
}


@dataclass(frozen=True, slots=True)
class _Crowd:
    """What is already in place around one seam, and how close each pinned atom may come to it.

    A pin is the alpha carbon of a rebuilt residue, but the folded residue beside it dictates
    more of that residue than its alpha carbon: its N as well, after an anchor; its C and O,
    before one (:mod:`dodo.construct.seams`). Those atoms are where the backbone will be built,
    so a pin whose alpha carbon is clear and whose carbonyl is inside a side chain is not a
    clear pin. MEASURED on dnmt3a, arf19 and p300 at seeds 0-11 with only the alpha carbon
    checked: 19 contacts between the pinned residue's backbone and a folded residue, one of them
    an oxygen 1.08 A from a histidine's ring nitrogen, in a region the pipeline reported clean.

    The limits are the ones each atom is held to everywhere else: the alpha carbon to
    :data:`~dodo.constants.CA_CLASH_DISTANCE` like every other alpha carbon the walk places, and
    N, C and O to the validator's :func:`~dodo.validate.clashes.contact_limit`. Against the
    folded residue the pin is bonded to, only atoms more than three bonds away count, and the
    alpha carbon is held to the validator's limit there too, since the walk's would reject the
    residue's own neighbour. MEASURED on the 1,896 folded residues of those three fixtures whose
    preceding residue is also folded: the input's own preceding residue passes this for 1,872
    of them with the alpha carbon alone and for the same 1,872 with C and O added, so the extra
    atoms cost nothing that is real; and of the 72 points of the circle, a median of 21 are
    clear and at a preferred phi.
    """

    xyz: np.ndarray
    #: Per pinned-atom name, the limit against each atom of :attr:`xyz`; zero where exempt.
    limits: dict[str, np.ndarray]

    def margin(self, atoms: Mapping[str, np.ndarray]) -> tuple[np.ndarray, list[tuple[str, float]]]:
        """How far inside or outside its limits each candidate is.

        Parameters
        ----------
        atoms
            Pinned-atom name to ``(k, 3)`` positions, one row per candidate.

        Returns
        -------
        tuple
            ``(margin, worst)``: per candidate, the smallest of distance minus limit over every
            atom pair -- negative when something is in contact -- and the pinned atom and
            distance that set it. Infinite, with an empty name, where nothing is near.
        """
        count = np.atleast_2d(next(iter(atoms.values()))).shape[0]
        margin = np.full(count, np.inf)
        worst: list[tuple[str, float]] = [("", float("inf"))] * count
        if self.xyz.shape[0] == 0:
            return margin, worst
        for name, positions in atoms.items():
            limit = self.limits[name]
            gaps = np.linalg.norm(
                np.atleast_2d(positions)[:, None, :] - self.xyz[None, :, :], axis=2
            )
            slack = np.where(limit[None, :] > 0.0, gaps - limit[None, :], np.inf)
            nearest = slack.argmin(axis=1)
            rows = np.arange(count)
            closer = slack[rows, nearest] < margin
            margin = np.where(closer, slack[rows, nearest], margin)
            for k in np.flatnonzero(closer):
                worst[int(k)] = (name, float(gaps[k, nearest[k]]))
        return margin, worst


def _crowd(
    structure: Structure, strict: np.ndarray, bonded: Mapping[int, str], atoms: Sequence[str]
) -> _Crowd:
    """Gather the placed atoms near a pinned residue, with the limit each of its atoms is held to.

    Parameters
    ----------
    structure
        The structure being built.
    strict
        The strict obstacle mask of the region (the anchors' alpha carbons exempt and nothing
        else), so that whatever it leaves out -- the region itself, loops still to be rebuilt,
        atoms that will not survive into the output -- is left out here too.
    bonded
        The folded residues the pinned residue is bonded to, as residue index to ``"n_anchor"``
        or ``"c_anchor"``. One of them, or both for a region of a single residue.
    atoms
        The pinned residue's atoms to prepare limits for, from ``N``, ``CA``, ``C`` and ``O``.
    """
    from ..validate.clashes import SKIPPED_ELEMENTS, contact_limit

    alpha = structure.ca_xyz
    # A pinned alpha carbon is one virtual bond from an anchor's and is held to the clash
    # distance; its N, C and O are nearer the anchor than that and their limits are smaller.
    reach = CA_CA_BOND_LENGTH + CA_CA_BOND_TOLERANCE + CA_CLASH_DISTANCE
    index = np.flatnonzero(strict)
    near = np.zeros(index.size, dtype=bool)
    for anchor in bonded:
        near |= np.linalg.norm(structure.xyz[index] - alpha[anchor], axis=1) <= reach
    index = index[near]
    names = structure.atom_name[index]
    elements = [str(e).upper() for e in structure.element[index]]
    hydrogen = np.array([e in SKIPPED_ELEMENTS for e in elements], dtype=bool)
    inside = np.zeros(index.size, dtype=bool)
    exempt = {name: np.zeros(index.size, dtype=bool) for name in atoms}
    for anchor, side in bonded.items():
        own = structure.atom_slice_for_residues(anchor, anchor + 1)
        here = (index >= own.start) & (index < own.stop)
        inside |= here
        proline = side == "c_anchor" and str(structure.residue_name[anchor]) == "PRO"
        for name in atoms:
            within = set(_SEAM_BONDED[side][name])
            if proline:
                within |= _SEAM_BONDED_PROLINE[name]
            exempt[name] |= here & np.isin(names, list(within))
    limits: dict[str, np.ndarray] = {}
    for name in atoms:
        element = name if name in ("N", "O") else "C"
        cache: dict[str, float] = {}
        limit = np.array(
            [cache.setdefault(e, contact_limit(element, e)) for e in elements], dtype=np.float64
        )
        # The validator does not judge hydrogens; the walk's rule for an alpha carbon does not
        # ask what element an obstacle is.
        limit[hydrogen] = 0.0
        if name == "CA":
            limit[~inside] = CA_CLASH_DISTANCE
        limit[exempt[name]] = 0.0
        limits[name] = limit
    return _Crowd(xyz=structure.xyz[index], limits=limits)


def _pseudo_angle(first: np.ndarray, vertex: np.ndarray, second: np.ndarray) -> np.ndarray:
    """CA-CA-CA angle in degrees at ``vertex``; ``first`` may be one point or many."""
    u = np.atleast_2d(first) - vertex
    v = second - vertex
    cosine = (u @ v) / (np.linalg.norm(u, axis=1) * float(np.linalg.norm(v)))
    angles: np.ndarray = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return angles


def _rank_c_pins(
    candidates: seams.PreviousResidue,
    seam: _Seam,
    *,
    crowd: _Crowd,
    start: np.ndarray | None,
    n_between: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, list[tuple[str, float]]]:
    """Order the C-side pin candidates for trying, and say which of them touch something.

    The circle is a real degree of freedom, so among the points that are clear of everything
    already in place the order is RANDOM -- drawn from ``rng`` -- within each grade of phi:

    1. **Clear** means the pinned residue's alpha carbon, and the C and O that the same point of
       the circle dictates, are all outside their limits. See :class:`_Crowd` for those.
    2. **A phi that residue takes in folded proteins** comes first -- the preferred ranges of
       :data:`~dodo.construct.seams.PHI_PREFERRED`, then the allowed ones, then anything.

    Points that are NOT clear come after every point that is, and in order of how nearly clear
    they are, not at random: when the circle has no clear point the pin has to be one of them,
    and the difference between them is not small. MEASURED on 2-residue gaps cut out of
    dnmt3a's folded domain, where the bond to the first residue leaves two short arcs of the
    circle: taking either at random put an alpha carbon 1.60 A from a placed atom.

    The angle the pin makes at the folded residue, with the residue beyond it, is NOT graded,
    because there is nothing for a grade to do. MEASURED over the 135,936 circle points of
    1,888 folded residues in dnmt3a, arf19 and p300: 20 of them (on 3 residues) make an angle
    outside the 75-179 degrees real backbones are observed in, and none of those is at a
    preferred or an allowed phi. :func:`_trace_defects` still reports one if it is built.

    One thing is not graded but required: the pin must leave the rest of the region
    **bridgeable**. With ``n_between`` residues still to place between ``start`` and the pin,
    their separation has to lie inside what that many bonds can span
    (:func:`~dodo.engines.walk.min_reach` to :func:`~dodo.engines.walk.max_reach`), or no walk
    can close onto it. With nothing between, it has to be one virtual bond.

    Returns
    -------
    tuple
        ``(order, touching, worst)``: indices into ``candidates`` in the order to try them --
        empty if none is bridgeable -- then, per candidate, whether any of its atoms is in
        contact, and the atom and distance that came closest to being.
    """
    points = np.atleast_2d(candidates.ca)
    count = points.shape[0]
    usable = np.ones(count, dtype=bool)
    spread = np.zeros(count)
    if start is not None:
        separation = np.linalg.norm(points - start, axis=1)
        if n_between > 0:
            bonds = n_between + 1
            usable = (separation >= min_reach(bonds)) & (separation <= max_reach(bonds))
        else:
            # Nothing to walk: the pin is bonded to ``start`` directly, so it wants to be one
            # virtual bond away. Everything within tolerance is usable; failing that, the best.
            spread = np.abs(separation - CA_CA_BOND_LENGTH)
            usable = spread <= CA_CA_BOND_TOLERANCE
            if not usable.any():
                usable = spread <= float(spread.min()) + 1e-9
    margin, worst = crowd.margin(
        {"CA": points, "C": np.atleast_2d(candidates.c), "O": np.atleast_2d(candidates.o)}
    )
    touching = margin < 0.0
    tier = np.zeros(count, dtype=np.int64)
    if seam.c_phi_tiers:
        phi = np.atleast_1d(candidates.phi)
        tier[:] = len(seam.c_phi_tiers)
        for rank in range(len(seam.c_phi_tiers) - 1, -1, -1):
            tier[seams.phi_in(phi, seam.c_phi_tiers[rank])] = rank

    shuffled = rng.permutation(count)
    shuffled = shuffled[usable[shuffled]]
    clear = shuffled[~touching[shuffled]]
    clear = clear[np.argsort(tier[clear], kind="stable")]
    crowded = shuffled[touching[shuffled]]
    crowded = crowded[np.argsort(-margin[crowded], kind="stable")]
    order: np.ndarray = np.concatenate([clear, crowded])
    return order, touching, worst


def _trace_defects(
    structure: Structure,
    span: Span,
    coords: np.ndarray,
    ca: np.ndarray,
    *,
    n_outer: np.ndarray | None,
    c_outer: np.ndarray | None,
) -> list[str]:
    """Virtual bonds and junction angles of a pinned region that are outside tolerance.

    A pin is placed, not sampled, so nothing has checked it against its neighbours: its bond to
    the next residue when there is nothing walked in between, or the angle it makes at the
    folded residue it is bonded to. Almost always these are fine by construction. Where two
    pins over-determine a region of one or two residues they need not be, and then the region
    is built as the pins give it and this says by how much it is off.

    Bonds are held to :data:`~dodo.constants.CA_CA_BOND_TOLERANCE`. Angles are held to the
    range real backbones are observed in, 75-179 degrees, and not to the narrower window the
    walk generates in: an angle a pin decides is set by a folded residue's own atoms, and
    MEASURED on the fixtures 22% of the angles real residues make fall outside the generation
    window while none falls outside the observed one. (Angles the walk decides are inside its
    window already; it would not have returned the conformer otherwise.)

    ``n_outer`` and ``c_outer`` are the alpha carbons beyond the two anchors, where there is
    one to measure an angle against.
    """
    labels: list[str] = []
    points: list[np.ndarray] = []
    rebuilt: list[bool] = []

    def add(index: int, xyz: np.ndarray, *, generated: bool) -> None:
        labels.append(structure.residue_id(index))
        points.append(xyz)
        rebuilt.append(generated)

    if span.n_anchor is not None:
        if n_outer is not None:
            add(span.n_anchor - 1, n_outer, generated=False)
        add(span.n_anchor, ca[span.n_anchor], generated=False)
    for offset, xyz in enumerate(coords):
        add(span.start + offset, xyz, generated=True)
    if span.c_anchor is not None:
        add(span.c_anchor, ca[span.c_anchor], generated=False)
        if c_outer is not None:
            add(span.c_anchor + 1, c_outer, generated=False)

    defects: list[str] = []
    for k in range(len(points) - 1):
        if not (rebuilt[k] or rebuilt[k + 1]):
            continue
        bond = float(np.linalg.norm(points[k + 1] - points[k]))
        if abs(bond - CA_CA_BOND_LENGTH) > CA_CA_BOND_TOLERANCE:
            defects.append(
                f"the alpha carbons of residues {labels[k]} and {labels[k + 1]} are "
                f"{bond:.2f} A apart, where a virtual bond is {CA_CA_BOND_LENGTH:.2f} A"
            )
    for k in range(1, len(points) - 1):
        if not (rebuilt[k - 1] or rebuilt[k] or rebuilt[k + 1]):
            continue
        angle = float(_pseudo_angle(points[k - 1], points[k], points[k + 1])[0])
        if not BACKBONE_ANGLE_OBSERVED_MIN <= angle <= BACKBONE_ANGLE_OBSERVED_MAX:
            defects.append(
                f"the alpha-carbon angle at residue {labels[k]} is {angle:.0f} degrees, outside "
                f"the {BACKBONE_ANGLE_OBSERVED_MIN:.0f}-{BACKBONE_ANGLE_OBSERVED_MAX:.0f} real "
                f"backbones show"
            )
    return defects


def _build_anchored(
    structure: Structure,
    *,
    span: Span,
    sequence: str,
    ca: np.ndarray,
    engine: object,
    rng: np.random.Generator,
    label: str,
    region_target: float | None,
    engine_target: float,
    mean_target: float | None,
    pin_seams: bool,
    pending: Sequence[Span],
    loose_junctions: Sequence[tuple[str, str]],
    reserved: np.ndarray | None = None,
) -> tuple[_Built | None, str | None]:
    """Build a region that has at least one anchor. Returns ``(built, None)`` or ``(None, why)``.

    **Pins.** Where the region meets a folded residue, that residue's own atoms say where the
    region's end residue goes -- exactly, after it; on a small circle, before it
    (:mod:`dodo.construct.seams`). So those residues are PLACED, and the walk builds only what
    lies between, anchored on the pins with the folded residues as the residues beyond them.
    The walk used to be asked to land its first and last residue within reach of the folded
    residues' atoms instead. That bound was only a maximum, so 79 of 84 seams it called closed
    had a non-physical angle or omega; and the atom the first residue had to be near was also
    an obstacle 3.2 A wide, so the strict clash pass below could never succeed.

    **The order things are tried in**, each step giving up as little as possible:

    1. *Both pins, strict obstacles* -- only the anchors' alpha carbons exempt. Up to
       :data:`_C_PIN_DRAWS` different C-side pins (more for a short region:
       :data:`_C_PIN_WALK_BUDGET`), since that pin is a draw and a different one changes the
       closure the walk has to make. A second pin costs nothing that the output shows.
       A region with a free end is asked, on its first walk only, to come within
       :data:`_PINNED_TARGET_ACCEPT_FRACTION` of its target, measured over the whole region.
       If that fails it is walked again -- same pin, same obstacles -- at the engine's own
       tolerance, and if that fails too, with the target given to the residues the engine
       places itself: what is asked of the target is given up before anything structural is.
    2. *Both pins, relaxed obstacles* -- the anchors' backbone atoms exempt too. This gives up
       clearance from a handful of atoms, by at most the difference between the clash distance
       and a contact, and is disclosed on the outcome. It comes BEFORE giving up a pin because
       of what an unpinned seam was measured to be: 79 of 84 non-physical.
    3. *The N-side pin alone*, strict then relaxed, when the region has both: the dictated end
       is kept and the drawn one is given up, since the dictated one is exact and the drawn one
       is the one the walk could not close onto.
    4. *No pins*, strict then relaxed -- what DODO did before pins. The seams are then whatever
       the walk happened to produce, which the outcome says; but a region left unbuilt is far
       more visible in a figure than a strained seam, so this is tried before giving up.

    MEASURED: on dnmt3a, arf19 and p300 at seeds 0-11, all 156 region builds finish at step 1
    (252 pins, none in contact with anything). Steps 2-4 are reached by short gaps inside a
    folded domain -- of 76 builds of a 3-residue gap cut out of dnmt3a's, 68 finish at step 1,
    2 at step 3 relaxed, 3 at step 4, and 3 are not built; before pins 20 were not built.

    A region whose anchors have no backbone atoms to pin against -- a CA-only model -- goes
    straight to the last step, and is built exactly as it always was.
    """
    n = len(sequence)
    seam = _seam(structure, span, pin_seams=pin_seams)
    n_anchor_ca = ca[span.n_anchor] if span.n_anchor is not None else None
    c_anchor_ca = ca[span.c_anchor] if span.c_anchor is not None else None
    n_outer = _outer_ca(structure, span.n_anchor, step=-1)
    c_outer = _outer_ca(structure, span.c_anchor, step=+1)
    loose = {name for name, _ in loose_junctions}
    notes = list(seam.notes)
    failure: str | None = None

    def obstacles(*, relaxed: bool) -> np.ndarray | None:
        return _obstacles_for_span(
            structure, span, exempt_anchor_backbone=relaxed, pending=pending, reserved=reserved
        )

    walks = 0
    # Whether a region with a free end is still asked for its target over the WHOLE region,
    # pinned residue included. Given up, for every later walk of the region, once its first
    # pin could not be walked from that way at either tolerance: see the end of walk().
    whole_region = True

    def walk(
        n_pin: np.ndarray | None,
        c_pin: np.ndarray | None,
        *,
        relaxed: bool,
        last_resort: bool = False,
        c_bonded: np.ndarray | None = None,
    ) -> tuple[np.ndarray | None, str | None]:
        nonlocal walks, whole_region
        walks += 1
        # The first walk of a pinned region gets the engine's whole attempt budget, and so does
        # the last resort, which is the build every region got before pins. Every walk between
        # the two is only reached when the first failed, and gets a fraction of it: see
        # _FALLBACK_ATTEMPTS. A region with nothing to pin against has two passes and always
        # has had; both keep the whole budget.
        offered = seam.n_pin is not None or seam.c_circle is not None

        def attempt(*, first: bool) -> tuple[np.ndarray | None, str | None]:
            cheaper = offered and not first and not last_resort
            return _walk_to_target(
                engine=_on_a_budget(engine, _FALLBACK_ATTEMPTS) if cheaper else engine,
                rng=rng,
                label=label,
                sequence=sequence,
                n_pin=n_pin,
                c_pin=c_pin,
                # The pinned residues' own atoms: the N that goes with the dictated alpha
                # carbon, and the C that goes with the point of the circle that was drawn.
                n_bonded=seam.n_pin_n if n_pin is not None else None,
                c_bonded=c_bonded if c_pin is not None else None,
                n_anchor=n_anchor_ca,
                c_anchor=c_anchor_ca,
                n_outer=n_outer,
                c_outer=c_outer,
                obstacles=obstacles(relaxed=relaxed),
                region_target=region_target,
                engine_target=engine_target,
                mean_target=mean_target,
                expected_loose=loose,
                # Only the first walk is held to the tighter target; see below.
                hold_to=_PINNED_TARGET_ACCEPT_FRACTION if first else None,
                whole_region=whole_region,
            )

        coords, why = attempt(first=walks == 1)
        pins = (n_pin is not None) + (c_pin is not None)
        steered_from_a_pin = region_target is not None and pins == 1 and n - pins >= 2
        if coords is None and walks == 1 and steered_from_a_pin:
            # A region with a free end whose first walk failed while held to the tighter
            # target. Before anything structural is given up -- clearance, then the pin --
            # give up what was asked of the TARGET, in two steps, on the same pin and against
            # the same obstacles. First the tightening: the tolerance the engine holds every
            # other region to. From here on nothing is held tighter.
            walks += 1
            coords, why = attempt(first=False)
            if coords is None:
                # Then the measure: the engine steers the residues it places itself, one bond
                # short of the region, which is what it did before it could measure from its
                # anchor. The region then finishes wherever the pinned bond leaves it, and the
                # report says how far from its target that is. This is what keeps a target
                # that cannot be met from costing the region: see
                # _PINNED_TARGET_ACCEPT_FRACTION. Every later walk asks the same way.
                walks += 1
                whole_region = False
                coords, why = attempt(first=False)
        return coords, why

    if seam.n_pin is not None or seam.c_circle is not None:
        # What is already in place near each seam, and whether the atoms a pin dictates are
        # clear of it: see _Crowd.
        strict = _obstacle_mask(structure, span, exempt_anchor_backbone=False, pending=pending)
        # A region of one residue is bonded to both anchors at once.
        bonded = {
            anchor: side
            for anchor, side in ((span.n_anchor, "n_anchor"), (span.c_anchor, "c_anchor"))
            if anchor is not None and (n == 1 or side == "n_anchor")
        }
        contacts: list[str] = []
        if seam.n_pin is not None and seam.n_pin_n is not None and span.n_anchor is not None:
            margin, worst = _crowd(structure, strict, bonded, ("N", "CA")).margin(
                {"N": seam.n_pin_n[None, :], "CA": seam.n_pin[None, :]}
            )
            if margin[0] < 0.0:
                contacts.append(
                    f"its first residue is pinned where the folded residue before it puts it, "
                    f"and there its {worst[0][0]} is {worst[0][1]:.2f} A from an atom already "
                    f"in place"
                )
        c_crowd = None
        if seam.c_circle is not None and span.c_anchor is not None:
            beside = {span.c_anchor: "c_anchor"}
            if n == 1 and span.n_anchor is not None:
                beside[span.n_anchor] = "n_anchor"
            c_crowd = _crowd(structure, strict, beside, ("CA", "C", "O"))

        def c_contact(worst: tuple[str, float]) -> str:
            return (
                f"its last residue is pinned on the circle the folded residue after it allows, "
                f"and no usable point of that circle is clear: its {worst[0]} is "
                f"{worst[1]:.2f} A from an atom already in place"
            )

        def finish(
            coords: np.ndarray, *, relaxed: bool, pinned: tuple[str, ...], extra: Sequence[str]
        ) -> _Built:
            found = [*contacts, *extra] if "n_anchor" in pinned else list(extra)
            defects = _trace_defects(structure, span, coords, ca, n_outer=n_outer, c_outer=c_outer)
            return _Built(
                coords=coords,
                relaxed=relaxed,
                pinned=pinned,
                # A single residue between two folded residues is placed from both at once and
                # sits on the second's circle: the first was not given up, only not exact.
                unpinned=tuple(side for side in offered if side not in pinned and n > 1),
                pin_contact=bool(found),
                notes=(*notes, *found, *defects),
            )

        both = ("n_anchor", "c_anchor")
        offered = tuple(
            side
            for side, pin in zip(both, (seam.n_pin, seam.c_circle), strict=True)
            if pin is not None
        )
        n_between = n - len(offered)
        if n_between <= 0:
            # One or two residues and nothing to walk: the pins ARE the region.
            return _pins_alone(
                seam,
                n=n,
                n_anchor_ca=n_anchor_ca,
                n_anchor_c=_anchor_atom(structure, span.n_anchor, "C"),
                c_crowd=c_crowd,
                rng=rng,
                finish=finish,
                c_contact=c_contact,
            ), None

        if seam.c_circle is not None and c_crowd is not None:
            order, touching, worst = _rank_c_pins(
                seam.c_circle,
                seam,
                crowd=c_crowd,
                start=seam.n_pin if seam.n_pin is not None else n_anchor_ca,
                n_between=n_between,
                rng=rng,
            )
            draws = [int(k) for k in order[: max(_C_PIN_DRAWS, _C_PIN_WALK_BUDGET // n_between)]]
            pinned = both if seam.n_pin is not None else ("c_anchor",)
            for relaxed in (False, True):
                # The relaxed pass retries the first few pins, not every pin a short region
                # was allowed: see _FALLBACK_ATTEMPTS for what it was measured to add.
                for k in draws[:_C_PIN_DRAWS] if relaxed else draws:
                    point = np.atleast_2d(seam.c_circle.ca)[k]
                    carbon = np.atleast_2d(seam.c_circle.c)[k]
                    coords, why = walk(seam.n_pin, point, relaxed=relaxed, c_bonded=carbon)
                    if coords is not None:
                        extra = [c_contact(worst[k])] if touching[k] else []
                        return finish(coords, relaxed=relaxed, pinned=pinned, extra=extra), None
                    failure = why
            if not draws:
                # KNOWN LIMIT. This is where a tight 3-residue gap ends up: its two pins less
                # than 5.43 A apart, as across a turn of helix, so that the one residue
                # between them would have to make an angle under 91 degrees, which real
                # backbones do and the walk does not. No pin is "bridgeable" by the walk's own
                # reach, the region falls through to the N-side pin alone (usually relaxed),
                # and its C-side seam is left to the walk. MEASURED: 15 of 768 gaps of 3 to 5
                # residues cut out of dnmt3a's folded domain. Placing that one residue directly
                # -- it lies on the circle where two spheres about the pins meet -- would close
                # them; nothing does that yet.
                failure = (
                    f"{label}: no position the folded residue after this region allows its last "
                    f"residue leaves the rest of the region bridgeable"
                )
            if seam.n_pin is not None:
                notes.append(
                    "its last residue was not pinned: no pin the folded residue after it "
                    "allows could be closed onto"
                )
        if seam.n_pin is not None:
            for relaxed in (False, True):
                coords, why = walk(seam.n_pin, None, relaxed=relaxed)
                if coords is not None:
                    return finish(coords, relaxed=relaxed, pinned=("n_anchor",), extra=()), None
                failure = why
        notes = [
            *seam.notes,
            "it could not be built with its end residues pinned to the folded residues beside "
            "it, so they are where the walk left them and the seams are not guaranteed",
        ]
        given_up = offered
    else:
        given_up = ()

    # No pins: every residue of the region is the walk's. TWO PASSES over the anchor
    # exemption, strictest first.
    #
    # A region is bonded to its anchors' alpha carbons, so those must always be exempt from
    # clash checking -- without that there is no way to attach the region at all. The
    # anchors' BACKBONE atoms are a different matter. The residue actually bonded to an
    # anchor does come closer to them than the clash distance (measured over 649,658
    # sequence-neighbour pairs, an alpha carbon sits 2.379 A from the next residue's N at
    # the 0.1st percentile and 3.280 A at the median), but a residue further along the
    # region has no such licence -- and exempting them region-wide let residues 3 to 16
    # positions away be placed against anchor backbone.
    #
    # So: try with only the alpha carbons exempt, which is the honest constraint, and fall
    # back to exempting the backbone only for a region that would otherwise not be built at
    # all. Measured over 36 structures, the strict pass alone takes contacts from 19 to 1
    # but takes unbuilt regions from 2 to 8, and an unbuilt region is far more visible in a
    # figure than a contact a fraction of an Angstrom inside the limit. This gets both:
    # strict where it is free, relaxed only where the alternative is leaving the region as
    # AlphaFold spaghetti.
    for exempt_backbone in (False, True):
        coords, why = walk(None, None, relaxed=exempt_backbone, last_resort=exempt_backbone)
        if coords is not None:
            return _Built(
                coords=coords, relaxed=exempt_backbone, unpinned=given_up, notes=tuple(notes)
            ), None
        failure = why
    return None, failure


def _pins_alone(
    seam: _Seam,
    *,
    n: int,
    n_anchor_ca: np.ndarray | None,
    n_anchor_c: np.ndarray | None,
    c_crowd: _Crowd | None,
    rng: np.random.Generator,
    finish: Callable[..., _Built],
    c_contact: Callable[[tuple[str, float]], str],
) -> _Built:
    """Build a region of one or two residues that its pins account for entirely.

    * **One residue between two folded residues.** Each says where it goes, and they do not
      agree: one point is not, in general, both the position the residue before dictates and on
      the circle the residue after allows. It goes on the circle, at the point nearest the
      dictated position. MEASURED by treating each of the 1,888 folded residues of dnmt3a, arf19
      and p300 that has a folded residue either side as such a gap:

          ====================  ==================  ========================
          where it is put       from the real CA    a virtual bond off >0.1 A
          ====================  ==================  ========================
          dictated position     0.169 A (median)    70.6% (all on the C side)
          **nearest on circle** 0.095 A             19.3% (all on the N side)
          midpoint of the two   0.096 A             42.3%
          ====================  ==================  ========================

      The circle is the tighter constraint -- it fixes two of the three coordinates from the
      next residue's own N and CA -- and the dictated position supplies the third. What is
      left over on the N side is reported when it is outside tolerance.
    * **One residue with a folded residue on one side only:** the dictated position, or a
      point of the circle one virtual bond from whatever precedes it.
    * **Two residues between two folded residues:** the first where it is dictated, the second
      on the circle where it is one virtual bond from the first -- exactly, when the circle has
      such a point, and as near as it comes when it does not.
    """
    fine = seam.c_fine
    if seam.n_pin is not None and n == 1 and (fine is None or c_crowd is None):
        return finish(seam.n_pin[None, :], relaxed=False, pinned=("n_anchor",), extra=())
    if fine is None or c_crowd is None:  # pragma: no cover - guarded by the caller
        raise GeometryError("A region its pins account for entirely must have a pin.")

    if seam.n_pin is not None and n == 1:
        candidates = np.atleast_2d(fine.ca)
        k = int(np.linalg.norm(candidates - seam.n_pin, axis=1).argmin())
        point = candidates[k]
        margin, worst = c_crowd.margin(
            {
                "CA": point[None, :],
                "C": np.atleast_2d(fine.c)[k : k + 1],
                "O": np.atleast_2d(fine.o)[k : k + 1],
            }
        )
        extra = [c_contact(worst[0])] if margin[0] < 0.0 else []
        if n_anchor_c is not None:
            reach = float(np.linalg.norm(point - n_anchor_c))
            if abs(reach - seams.C_TO_NEXT_CA) > CA_CA_BOND_TOLERANCE:
                extra.append(
                    f"it is one residue between two folded residues, which do not agree on "
                    f"where it goes: on the circle the residue after it allows, its alpha "
                    f"carbon is {reach:.2f} A from the carbonyl carbon of the residue before "
                    f"it, where a peptide bond puts it {seams.C_TO_NEXT_CA:.2f} A"
                )
        built = finish(point[None, :], relaxed=False, pinned=("c_anchor",), extra=())
        return replace(built, pin_contact=bool(margin[0] < 0.0), notes=(*built.notes, *extra))

    start = seam.n_pin if seam.n_pin is not None else n_anchor_ca
    order, touching, worst = _rank_c_pins(
        fine,
        seam,
        crowd=c_crowd,
        start=start,
        n_between=0,
        rng=rng,
    )
    k = int(order[0])
    point = np.atleast_2d(fine.ca)[k]
    extra = [c_contact(worst[k])] if touching[k] else []
    if seam.n_pin is not None:
        return finish(
            np.vstack([seam.n_pin, point]),
            relaxed=False,
            pinned=("n_anchor", "c_anchor"),
            extra=extra,
        )
    return finish(point[None, :], relaxed=False, pinned=("c_anchor",), extra=extra)


def _walk_to_target(
    *,
    engine: object,
    rng: np.random.Generator,
    label: str,
    sequence: str,
    n_pin: np.ndarray | None,
    c_pin: np.ndarray | None,
    n_bonded: np.ndarray | None = None,
    c_bonded: np.ndarray | None = None,
    n_anchor: np.ndarray | None,
    c_anchor: np.ndarray | None,
    n_outer: np.ndarray | None,
    c_outer: np.ndarray | None,
    obstacles: np.ndarray | None,
    region_target: float | None,
    engine_target: float,
    mean_target: float | None,
    expected_loose: set[str],
    hold_to: float | None = None,
    whole_region: bool = True,
) -> tuple[np.ndarray | None, str | None]:
    """Walk what lies between the pins, and return the alpha carbons of the WHOLE region.

    ``n_bonded`` and ``c_bonded`` are the pinned residues' own backbone atoms -- the N of the
    residue pinned after a folded one, the C of the one pinned before -- and go to the engine
    with the windows of :func:`_pin_windows`.

    **A region with a free end and a pin at the other.** Its target describes the whole
    region, pinned residue included, and the pinned residue is the walk's anchor. So the engine
    is asked to measure from its anchor (``end_to_end_from_anchor``), with the target as it
    stands, and -- when ``hold_to`` is given -- is held to that fraction of it rather than to
    its own tolerance. One call. This used to be a loop here: the engine could only steer the
    residues it placed itself, one bond short of the region, so the whole region was measured
    after each walk and the walk redrawn -- up to twelve times -- until it came within 2%.

    ``whole_region=False`` asks the old way, once: the target goes to the residues the engine
    places itself, clamped to what one bond fewer can span, and the pinned bond adds what it
    adds. :func:`_build_anchored` falls back to it for a region whose target the engine cannot
    meet from the pin.
    """
    n = len(sequence)
    low = 1 if n_pin is not None else 0
    high = n - (1 if c_pin is not None else 0)
    walked_residues = high - low

    def assemble(walked: np.ndarray) -> np.ndarray:
        parts = [walked]
        if n_pin is not None:
            parts.insert(0, n_pin[None, :])
        if c_pin is not None:
            parts.append(c_pin[None, :])
        return np.vstack(parts)

    # Only a region with a free end has a target of its own (region_target), and a pin on a
    # region with a free end is the one anchor its walk has.
    steered = (
        region_target is not None
        and (n_pin is not None or c_pin is not None)
        and walked_residues >= 2
    )
    from_pin = steered and whole_region
    target = engine_target
    if steered and region_target is not None:
        # From the pin to the free end is one bond per walked residue; between the first and
        # last residue the engine places, one fewer. A target outside what that many bonds can
        # span is asked for at the nearest distance they can, as it always was; the outcome
        # reports what was achieved against what was requested.
        bonds = walked_residues if from_pin else walked_residues - 1
        target = min(max(region_target, min_reach(bonds)), max_reach(bonds))
        if from_pin and hold_to is not None:
            engine = _held_to(engine, hold_to)
    walked, failed = _walk(
        engine=engine,
        rng=rng,
        label=label,
        sequence=sequence[low:high],
        n_anchor=n_pin if n_pin is not None else n_anchor,
        c_anchor=c_pin if c_pin is not None else c_anchor,
        # Beyond a pin is the folded residue it is bonded to; beyond an unpinned anchor, the
        # residue the pipeline has always supplied.
        n_outer=n_anchor if n_pin is not None else n_outer,
        c_outer=c_anchor if c_pin is not None else c_outer,
        n_bonded=n_bonded if n_pin is not None else None,
        c_bonded=c_bonded if c_pin is not None else None,
        obstacles=obstacles,
        target=target,
        from_anchor=from_pin,
        mean_target=mean_target,
        expected_loose={
            name
            for name, pin in (("n_anchor", n_pin), ("c_anchor", c_pin))
            if pin is None and name in expected_loose
        },
    )
    return (None, failed) if walked is None else (assemble(walked), None)


def _walk(
    *,
    engine: object,
    rng: np.random.Generator,
    label: str,
    sequence: str,
    n_anchor: np.ndarray | None,
    c_anchor: np.ndarray | None,
    n_outer: np.ndarray | None,
    c_outer: np.ndarray | None,
    obstacles: np.ndarray | None,
    target: float,
    mean_target: float | None,
    expected_loose: set[str],
    n_bonded: np.ndarray | None = None,
    c_bonded: np.ndarray | None = None,
    from_anchor: bool = False,
) -> tuple[np.ndarray | None, str | None]:
    """One engine call. Returns ``(coordinates, None)`` or ``(None, why it failed)``.

    ``n_bonded`` and ``c_bonded`` are for an anchor that is a PIN: the pinned residue's own N,
    or C, which the folded residue beside it dictated along with its alpha carbon. The engine
    is given each with the window of :func:`_pin_windows`, so that the residue it places next
    to the pin leaves the pinned residue a backbone that can be built. ``from_anchor`` has the
    engine measure a region with one anchor from that anchor: see :func:`_walk_to_target`.

    Before the engine is called, the junctions this request leaves unconstrained -- an anchor
    with no residue beyond it -- are compared with the ones :func:`_loose_junctions` found a
    reason for. Anything else is the pipeline failing to pass on a residue it has, and raises
    the engine's own warning class as an error rather than building with a junction nobody
    meant to leave open.
    """
    from ..engines.base import IDRRequest

    after_pin, before_pin = _pin_windows()
    request = IDRRequest(
        sequence=sequence,
        n_residues=len(sequence),
        target_end_to_end=target,
        n_anchor_xyz=n_anchor,
        c_anchor_xyz=c_anchor,
        n_anchor_prev_xyz=n_outer if n_anchor is not None else None,
        c_anchor_next_xyz=c_outer if c_anchor is not None else None,
        n_anchor_bonded_xyz=n_bonded if n_anchor is not None else None,
        n_anchor_bonded_window=after_pin if n_bonded is not None and n_anchor is not None else None,
        c_anchor_bonded_xyz=c_bonded if c_anchor is not None else None,
        c_anchor_bonded_window=(
            before_pin if c_bonded is not None and c_anchor is not None else None
        ),
        end_to_end_from_anchor=from_anchor,
        # The ensemble mean, not this model's draw: see IDRRequest.ensemble_mean_end_to_end.
        ensemble_mean_end_to_end=mean_target,
        n_conformations=1,
    )
    unexpected = set(request.unconstrained_junctions) - expected_loose
    if unexpected:
        raise _junction_warning()(
            f"The pipeline built a request that leaves the junction at "
            f"{' and '.join(sorted(unexpected))} unconstrained although a residue beyond that "
            f"anchor exists. This is a DODO bug: the outer residue was not passed on."
        )
    try:
        attempt = engine.generate(request, obstacles=obstacles, rng=rng)  # type: ignore[attr-defined]
    except DodoError as exc:
        return None, f"{label}: {type(exc).__name__}: {exc}"
    if not bool(attempt.success[0]):
        return None, f"{label}: the engine reported failure for this conformer"
    coords: np.ndarray = attempt.ca_coords[0]
    return coords, None


#: How many independent draws a region with no anchors gets to land clear of the already-placed
#: atoms before it is reported unbuilt. Each attempt is a full fresh conformer, so the budget is
#: spent only when the input centroid is genuinely crowded -- the common case (a single-chain
#: input, no obstacles at all) accepts the first draw and never pays for the rest.
_FREE_REGION_PLACEMENT_ATTEMPTS = 16

#: How many rigid orientations each draw is tried in (the first is always the engine's own).
#: The draw fixes the conformer's SHAPE; its centroid is pinned to the input region's centroid,
#: so the one placement freedom left is a rotation about that point -- which changes nothing
#: about the internal geometry or the centre of mass. Searching it is what makes a
#: crowded-but-placeable neighbourhood placeable at all: measured on 6kn7's two anchor-free
#: chains, a fresh draw lands clear in its arriving orientation only ~2.5% of the time, and
#: about half of all conformers have SOME clear orientation -- shape draws cost a full walk,
#: orientations cost one KD-tree query each, so the search budget belongs here.
_FREE_REGION_ORIENTATIONS_PER_DRAW = 64

#: Hill-climb steps spent refining the draw's best near-miss orientation. The clear fraction of
#: rotation space can be well under 1/64, but near-misses a fraction of an Angstrom inside the
#: limit are common there -- small random tilts of the best orientation found, keeping
#: improvements, recover those for the cost of one KD-tree query per step.
_FREE_REGION_REFINE_STEPS = 32

#: Standard deviation, in radians (~9 degrees), of the small tilts used by the refinement.
_FREE_REGION_REFINE_TILT = 0.15


def _uniform_random_rotation(rng: np.random.Generator) -> np.ndarray:
    """Rotation matrix drawn uniformly from SO(3), via a normalised Gaussian quaternion."""
    quaternion = rng.normal(size=4)
    quaternion /= np.linalg.norm(quaternion)
    w, x, y, z = quaternion
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ]
    )


def _small_rotation(rng: np.random.Generator, sigma: float) -> np.ndarray:
    """Rotation matrix for a small random tilt: uniform axis, Gaussian angle of width ``sigma``."""
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    angle = rng.normal(scale=sigma)
    x, y, z = axis
    c, s, t = np.cos(angle), np.sin(angle), 1.0 - np.cos(angle)
    return np.array(
        [
            [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
            [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
            [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
        ]
    )


def _build_free_region(
    structure: Structure,
    *,
    span: Span,
    request: IDRRequest,
    engine: object,
    rng: np.random.Generator,
    label: str,
    reserved: np.ndarray | None = None,
) -> tuple[IDRResult | None, np.ndarray | None, str | None]:
    """Build a region with no anchors at all and land it on the input region's centroid.

    The engine builds a free region in its own frame, with residue 0 at the world origin, and
    its documented contract for that case is "pass obstacles=None and place the region
    afterwards" (the alternative it offers is an anchor to grow from, which this region does
    not have). World-frame obstacles must NOT be handed to a walk that is not in the world
    frame: they abort the build outright whenever another chain happens to sit within the
    clash distance of the world origin -- real AlphaFold files do -- and they protect nothing
    at the place the region actually ends up.

    So: the walk runs unobstructed, each draw is centred on the INPUT region's centroid -- of
    its observed residues only, never of residues filled in from a reference sequence -- and
    tried in several rigid orientations about it (see _FREE_REGION_ORIENTATIONS_PER_DRAW), and
    the FINAL position is checked against the world-frame obstacles under the same rule the
    engine enforces during growth (every alpha carbon at least
    :data:`~dodo.constants.CA_CLASH_DISTANCE` from the nearest obstacle atom). A draw that
    lands badly is retried; a region that cannot land clear in any draw or orientation is
    reported unbuilt -- leaving the input coordinates in place -- rather than written on top
    of another chain with a report that says clean.

    Centring on the input centroid, rather than pinning any single residue, is what keeps a
    multi-model ensemble usable: every model starts from the same base copy, so all models
    share one centre of mass and none share an artificial common atom.

    Returns
    -------
    tuple
        ``(result, placed_ca, failure)``: the accepted engine result and its world-frame CA
        coordinates, or ``(None, None, reason)``.
    """
    from scipy.spatial import cKDTree

    # exempt_anchor_backbone is moot with no anchors; both settings yield the same set.
    obstacles = _obstacles_for_span(
        structure, span, exempt_anchor_backbone=False, reserved=reserved
    )
    obstacle_tree = cKDTree(obstacles) if obstacles is not None else None
    # The centroid of what the input actually modelled. An inserted residue's alpha carbon is a
    # placeholder strung along a straight line off the end of the chain, so averaging those in
    # drags the "input position" toward nowhere: measured with 200 residues added to a
    # 60-residue chain, 323.7 A from where the chain is.
    region_ca = structure.ca_xyz[span.slice]
    observed = ~structure.inserted[span.slice]
    input_centroid = (region_ca[observed] if observed.any() else region_ca).mean(axis=0)

    failure: str | None = None
    for _ in range(_FREE_REGION_PLACEMENT_ATTEMPTS):
        try:
            attempt = engine.generate(request, obstacles=None, rng=rng)  # type: ignore[attr-defined]
        except DodoError as exc:
            # Raised while resolving the plan -- an unsatisfiable target, invalid fixed
            # geometry -- which depends only on the request, so a retry would fail identically.
            return None, None, f"{label}: {type(exc).__name__}: {exc}"
        if not bool(attempt.success[0]):
            failure = f"{label}: the engine reported failure for this conformer"
            continue
        ca = attempt.ca_coords[0]
        centred = ca - ca.mean(axis=0)

        def clearance_of(placed: np.ndarray) -> float:
            if obstacle_tree is None:
                return float("inf")
            return float(obstacle_tree.query(placed)[0].min())

        best_rotation = np.eye(3)
        best_clearance = -1.0
        for orientation in range(_FREE_REGION_ORIENTATIONS_PER_DRAW):
            # Rotations are drawn lazily, so the no-obstacle case (a single-chain input)
            # accepts the identity immediately and consumes nothing from the rng.
            rotation = np.eye(3) if orientation == 0 else _uniform_random_rotation(rng)
            placed = centred @ rotation.T + input_centroid
            clearance = clearance_of(placed)
            if clearance >= CA_CLASH_DISTANCE:
                return attempt, placed, None
            if clearance > best_clearance:
                best_rotation, best_clearance = rotation, clearance
        # Random sampling missed; hill-climb the nearest miss. The clear region of rotation
        # space can be far smaller than 1/ORIENTATIONS, but when it exists at all the best
        # random orientation tends to sit a fraction of an Angstrom inside the limit.
        for _ in range(_FREE_REGION_REFINE_STEPS):
            candidate = _small_rotation(rng, _FREE_REGION_REFINE_TILT) @ best_rotation
            placed = centred @ candidate.T + input_centroid
            clearance = clearance_of(placed)
            if clearance >= CA_CLASH_DISTANCE:
                return attempt, placed, None
            if clearance > best_clearance:
                best_rotation, best_clearance = candidate, clearance
        failure = (
            f"{label}: {_FREE_REGION_PLACEMENT_ATTEMPTS} independent draws, each tried in "
            f"{_FREE_REGION_ORIENTATIONS_PER_DRAW} orientations about the region's input "
            f"centroid, all clashed with already-placed atoms; the input coordinates are "
            f"left as-is"
        )
    return None, None, failure


def _outer_ca(structure: Structure, anchor: int | None, *, step: int) -> np.ndarray | None:
    """CA one step beyond an anchor, for constraining the junction angle centred on it.

    ``None`` when there is no such coordinate to give: the region has no anchor on this side,
    or :func:`_missing_outer` says why the residue beyond it cannot be used.
    """
    if anchor is None or _missing_outer(structure, anchor, step=step) is not None:
        return None
    coords: np.ndarray = structure.ca_xyz[anchor + step]
    return coords


def _missing_outer(structure: Structure, anchor: int, *, step: int) -> str | None:
    """Why the residue one step beyond ``anchor`` cannot pin its junction angle, or ``None``.

    Two reasons, both legitimate rather than errors:

    * **The anchor is the first or last residue of its chain.** There is no residue beyond it,
      and so no pseudo-angle centred on it at all.
    * **The residue beyond it is an inserted placeholder nothing has built yet.** Its
      coordinate is a point on a straight line, not a position. Handing it to the engine made
      the engine check the anchor's bond to it, find 1.7-2.0 A where 3.81 A is required, and
      fail the region as "the chain is broken" -- so one observed residue between two unresolved
      stretches lost both of them. The junction is settled when that neighbouring region is
      built, which uses THIS region's finished residue as its own outer anchor.
    """
    outer = anchor + step
    chain = structure.chains[int(structure.chain_index[anchor])]
    side = "N-terminal" if step < 0 else "C-terminal"
    if not (chain.span.start <= outer < chain.span.stop):
        end = "first" if step < 0 else "last"
        return (
            f"its {side} anchor is the {end} residue of the chain, so there is no residue "
            f"beyond it and no junction angle there to constrain"
        )
    if bool(structure.inserted[outer]):
        owner = chain.domain_at(outer)
        generated = owner is not None and any(outer in s for s in owner.generated_spans())
        if not generated:
            return (
                f"the residue beyond its {side} anchor was missing from the input and had not "
                f"been built yet, so that junction's angle was left to the region built after it"
            )
    return None


def _loose_junctions(structure: Structure, span: Span) -> list[tuple[str, str]]:
    """Anchors of ``span`` the pipeline cannot supply an outer residue for, each with the reason.

    Names are the engine's own (``"n_anchor"``, ``"c_anchor"``), in the order it reports them.
    """
    loose: list[tuple[str, str]] = []
    for name, anchor, step in (("n_anchor", span.n_anchor, -1), ("c_anchor", span.c_anchor, +1)):
        if anchor is None:
            continue
        why = _missing_outer(structure, anchor, step=step)
        if why is not None:
            loose.append((name, why))
    return loose


def _anchor_atom(structure: Structure, residue: int | None, name: str) -> np.ndarray | None:
    """Coordinate of one fixed anchor atom, or ``None`` when the input does not contain it."""
    if residue is None:
        return None
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    for index in range(atoms.start, atoms.stop):
        if str(structure.atom_name[index]) == name:
            coordinate: np.ndarray = structure.xyz[index]
            return coordinate
    return None


def _obstacles_for_span(
    structure: Structure,
    span: Span,
    *,
    exempt_anchor_backbone: bool = True,
    pending: Sequence[Span] = (),
    reserved: np.ndarray | None = None,
) -> np.ndarray | None:
    """Already-placed atoms the region must avoid, and the places it must leave free.

    The region's own residues are excluded, since the engine handles self-avoidance internally.
    Its anchors are only *partly* excluded, and how far is the caller's choice -- see
    :func:`_build_region`, which tries the strict setting first.

    Parameters
    ----------
    structure
        The structure being built.
    span
        The region about to be rebuilt.
    pending
        Loops that will be rebuilt LATER in this model. A loop lives inside a folded domain, and
        a folded domain is an obstacle from the outset -- so until a loop's turn comes, the atoms
        the input gave it are in the obstacle set, although they are about to be replaced. A
        loop built early was therefore made to avoid geometry that would not exist in the
        output: measured on the two-chain dnmt3a fixture, all 86 atoms of chain B's loop were
        obstacles to chain A's. Naming them here takes them out. A loop that then FAILS keeps
        its input atoms and is an obstacle again from that point on, which the caller arranges
        by no longer listing it.
    reserved
        ``(k, 3)`` positions that are empty now and will not be: where the pinned end residues
        of regions still to be built are going to go (:func:`_pin_sites`). They are obstacles
        like any alpha carbon. Without them a region built early has no reason to stay off a
        spot that a later region has no choice about. MEASURED over the two-chain dnmt3a
        fixture and five multi-chain predictions at seeds 0-2: of 226 regions, 4 had an end
        residue pinned inside the clash distance of a residue DODO itself had built earlier --
        one of them 0.83 A from it, alpha carbon to alpha carbon.
    exempt_anchor_backbone
        Also exempt the anchors' N, C and O (and proline's CD), not just their alpha carbons.

        The alpha carbons are *always* exempt: the region is bonded to them, and treating them
        as obstacles would leave no way to attach the region at all.

        The backbone is a judgement call. The residue actually bonded to an anchor does come
        closer to that backbone than the clash distance -- measured over 649,658
        sequence-neighbour pairs, an alpha carbon sits 2.379 A from the next residue's N at the
        0.1st percentile and 3.280 A at the median, so the median real junction is already inside
        the 3.20 A limit. But this exemption is not per-residue, so granting it also lets a
        residue 3 to 16 positions further along be placed against anchor backbone, which has no
        such justification. Hence: off for the first attempt, on only as a fallback.

    Notes
    -----
    Exempting the whole anchor *residue*, as this once did, is a defect rather than a
    conservative simplification: the region is bonded to the anchor's CA but has no bonded
    relationship to its *side chain*, so a blanket exemption let the walk place an alpha carbon
    straight through it, producing overlaps at 0.871-0.944 A -- below the shortest bond in any
    protein -- in output the pipeline reported as clean.
    """
    mask = _obstacle_mask(
        structure, span, exempt_anchor_backbone=exempt_anchor_backbone, pending=pending
    )
    if reserved is not None and reserved.shape[0]:
        return np.vstack([structure.xyz[mask], reserved])
    if not mask.any():
        return None
    coords: np.ndarray = structure.xyz[mask]
    return coords


def _pin_sites(structure: Structure, span: Span) -> np.ndarray:
    """Where the pinned end residues of a region will go, as ``(k, 3)`` positions.

    The position the residue before the region dictates for its first alpha carbon, and every
    point of the circle the residue after it allows its last. Empty for a region with nothing
    to pin against. See :func:`_obstacles_for_span` for what they are used for; they are known
    as soon as the folded domains are in place, which is before anything is built.
    """
    seam = _seam(structure, span, pin_seams=True)
    sites: list[np.ndarray] = []
    if seam.n_pin is not None:
        sites.append(seam.n_pin[None, :])
    if seam.c_circle is not None:
        sites.append(np.atleast_2d(seam.c_circle.ca))
    return np.vstack(sites) if sites else np.zeros((0, 3))


def _obstacle_mask(
    structure: Structure,
    span: Span,
    *,
    exempt_anchor_backbone: bool,
    pending: Sequence[Span] = (),
) -> np.ndarray:
    """Boolean atom mask behind :func:`_obstacles_for_span`, for a caller that needs identities."""
    mask = structure.placed_atom_mask()
    mask[structure.atom_slice_for_residues(span.start, span.stop)] = False
    for later in pending:
        mask[structure.atom_slice_for_residues(later.start, later.stop)] = False
    # Do not ask the engine to avoid atoms that will not survive into the output. Rebuilt
    # regions are reduced to alpha carbons by _drop_non_ca_from_rebuilt, so their N/C/O and side
    # chains are phantoms: avoiding them makes the build strictly harder than the real problem
    # without making the result any better. Measured on p300, they were 42-52% of the obstacle
    # set for every region.
    mask &= ~_doomed_atom_mask(structure)
    for anchor in (span.n_anchor, span.c_anchor):
        if anchor is None:
            continue
        atoms = structure.atom_slice_for_residues(anchor, anchor + 1)
        exempt = set(ANCHOR_ALWAYS_EXEMPT_ATOMS)
        if exempt_anchor_backbone:
            exempt |= ANCHOR_EXEMPT_ATOMS
            exempt |= ANCHOR_EXEMPT_ATOMS_BY_RESIDUE.get(
                str(structure.residue_name[anchor]), frozenset()
            )
        names = structure.atom_name[atoms]
        mask[atoms] = mask[atoms] & ~np.isin(names, list(exempt))
    return mask


class _Progress:
    """One progress bar, reused across every stage of a rebuild.

    Wraps tqdm rather than exposing it, for two reasons. A rebuild is slow enough that silence
    reads as a hang, and the bar has to be genuinely optional: writing carriage returns into a
    piped log or a notebook cell is worse than showing nothing.

    **Stages, not just the region loop.** Rebuilding the regions used to be the only part with a
    bar, which was fine while every input was a single AlphaFold chain that parsed in a tenth of
    a second. On a 597 MB, 4.9-million-atom nuclear pore the reader alone runs for two minutes
    before the bar exists, and everything between it and the build -- region identification,
    filling in unmodelled residues, finding rigid units, positioning them -- is silent too. One
    bar that is relabelled and reset per stage keeps the terminal to a single line while still
    saying which part of the process is running and how far into it.

    Every stage has to produce *updates*, not just a label: tqdm only redraws when something
    advances, so a stage that sets a description and then works silently leaves a frozen line on
    screen, which is exactly the thing this is meant to prevent.
    """

    __slots__ = ("_bar", "_pending")

    #: A stage whose size is known: show the percentage and the bar.
    _MEASURED = "{desc}: {percentage:3.0f}%|{bar}| {n_fmt}/{total_fmt} {unit} [{elapsed}]"
    #: A stage whose size is not known until it finishes -- reading a file, mostly. No bar and
    #: no percentage, because both would be lies; the count and the clock still move.
    _OPEN_ENDED = "{desc}: {n_fmt} {unit} [{elapsed}]"

    def __init__(self) -> None:
        from tqdm.auto import tqdm

        self._bar = tqdm(
            total=None,
            unit="",
            desc="starting",
            bar_format=self._OPEN_ENDED,
            leave=False,
        )
        self._pending: list[list[int]] = []

    def batched(self, batch: int) -> Callable[[int], None]:
        """Return a callback that advances once per ``batch`` items rather than per item.

        Reading 4.9 million atoms is the case that needs it: one tqdm update per row costs more
        than the parsing does, while one per twenty thousand is free and still redraws several
        times a second. The remainder is flushed when the stage ends, so a stage smaller than one
        batch does not finish showing zero.
        """
        counter = [0]
        self._pending.append(counter)

        def advance(amount: int = 1) -> None:
            counter[0] += amount
            if counter[0] >= batch:
                self._bar.update(counter[0])
                counter[0] = 0

        return advance

    def _flush(self) -> None:
        for counter in self._pending:
            if counter[0]:
                self._bar.update(counter[0])
                counter[0] = 0
        self._pending.clear()

    def stage(self, label: str, total: int | None = None, unit: str = "") -> None:
        """Begin a new stage, resetting the count.

        ``total=None`` means the size is not known in advance; the bar then shows the running
        count and the elapsed time instead of a percentage.
        """
        self._flush()
        # Label, unit and format BEFORE reset, and the label without a refresh of its own.
        # tqdm redraws inside reset(), so setting them afterwards paints one frame carrying the
        # previous stage's name against the new stage's total -- which is how "positioning
        # folded domains: 0/6752 units" appeared on screen, quoting the residue count of the
        # stage after it.
        self._bar.unit = unit
        self._bar.bar_format = self._MEASURED if total else self._OPEN_ENDED
        self._bar.set_description_str(label, refresh=False)
        self._bar.reset(total=total)

    def advance(self, amount: int = 1) -> None:
        self._bar.update(amount)

    def describe(self, text: str) -> None:
        """Relabel without resetting, so a long second phase is not mistaken for a stall."""
        self._bar.set_description_str(text)

    def next_model(self, done: int, total: int) -> None:
        if total > 1:
            # set_description_str, not set_description: the latter appends its own colon, and the
            # bar_format already has one, which reads as "rebuilding (model 2/3): :".
            self._bar.set_description_str(f"rebuilding (model {min(done + 1, total)}/{total})")

    def close(self) -> None:
        self._flush()
        self._bar.close()


class _NoProgress:
    """The do-nothing tracker, so the pipeline never branches on whether a bar exists."""

    __slots__ = ()

    def stage(self, label: str, total: int | None = None, unit: str = "") -> None:
        return

    def batched(self, batch: int) -> Callable[[int], None]:
        return self.advance

    def advance(self, amount: int = 1) -> None:
        return

    def describe(self, text: str) -> None:
        return

    def next_model(self, done: int, total: int) -> None:
        return

    def close(self) -> None:
        return


def _progress_bar(requested: bool | None) -> _Progress | _NoProgress:
    """Build a progress tracker, or a no-op stand-in.

    ``None`` means decide from the environment: a bar on an interactive terminal, silence when
    stderr is redirected. tqdm is a hard dependency, but an ImportError is still tolerated rather
    than allowed to take down a rebuild -- failing a structure build over a progress bar would be
    absurd.
    """
    if requested is False:
        return _NoProgress()
    if requested is None and not sys.stderr.isatty():
        return _NoProgress()
    try:
        return _Progress()
    except ImportError:
        return _NoProgress()


def _loop_engine() -> object:
    """Return the engine loops are built with, which is ALWAYS the self-avoiding walk.

    Not the engine the caller asked for, and this is not a limitation to be lifted later -- a loop
    is the one region type a generative IDR model structurally cannot serve.

    A loop is pinned at both ends inside a SINGLE folded domain, and that domain is not DODO's to
    move. Its end-to-end distance is therefore already decided by geometry, exactly, before anything
    is generated. STARLING conditions on sequence alone and returns a distribution: measured on
    dnmt3a's regions, its end-to-end distances scatter with a standard deviation of 41% of the mean,
    so the chance a conformer happens to land on the one distance a loop's anchors permit is small,
    and there is no second lever -- unlike a connecting IDR, where the domains can be moved to suit
    the conformer.

    Sending loops to STARLING anyway is what produced ``residues 1712-1726: NOT BUILT (loop in FD
    1578-1830)`` on p300: every loop in the structure failed while the IDRs around them built.
    """
    from ..engines.walk import SelfAvoidingWalk

    return SelfAvoidingWalk()


def _make_engine(engine_name: str) -> object:
    """Build the conformation engine for a rebuild.

    Called ONCE, not once per model, so a per-sequence cache inside the engine survives across
    models rather than being rebuilt for each one.
    """
    from ..engines.walk import SelfAvoidingWalk

    if engine_name == "walk":
        return SelfAvoidingWalk()
    raise InvalidParameterError(f"Unknown engine {engine_name!r}. Use 'walk'.")


def _rebuild_one_model(
    structure: Structure,
    *,
    model: int,
    mode: str,
    engine: object,
    rng: np.random.Generator,
    min_length: int,
    model_targets: dict[tuple[str, int, int], np.ndarray],
    close_backbone_seams: bool = True,
    on_region_done: Callable[[int], None] | None = None,
    breaks: Sequence[NumberingBreak] | None = None,
) -> list[RegionOutcome]:
    """Rebuild every loop and IDR of one model, in place. Returns per-region outcomes.

    Takes a built ``engine`` rather than its name so that one instance spans every model; see
    :func:`_make_engine`.

    ``on_region_done`` is called with each region's residue count as it finishes, built or not,
    which is what drives the progress bar. Weighted by residues rather than counting regions
    because region lengths differ by two orders of magnitude -- on p300 they run from 10 to 583 --
    so a bar that advanced once per region would sit still through the only part that takes time.
    """
    outcomes: list[RegionOutcome] = []
    # Folded domains are already positioned (step 3 ran before this), so they are obstacles
    # from the outset. `placed`, not `rebuilt`: their atoms are moved rigidly, never generated.
    for domain in structure.folded_domains():
        domain.placed = True

    # A region too short to build is an obstacle from the outset too, and for the same reason:
    # its coordinates are already final. The skip is decided by length alone (see
    # skipped_for_length), so it is known BEFORE anything is built rather than discovered when
    # its turn comes -- and marking it only when its turn comes is what let every longer region
    # ahead of it in the loop below be built straight through it. `placed`, not `rebuilt`: these
    # are the INPUT coordinates, kept deliberately, so they must not be attributed to DODO or
    # stripped of their side chains (Domain.generated_spans is keyed on `rebuilt`, which stays
    # False here).
    #
    # This is the forward half of the obstacle set. The backward half -- a region whose build
    # FAILED must be avoided by regions built after it -- is handled at the end of the loop
    # below. Only the length skip can be known in advance: a build failure cannot, and a region
    # that is ABOUT to be rebuilt must not be avoided at its input coordinates, since those are
    # exactly the coordinates that are about to be replaced.
    #
    # The same goes for a region that cannot be built because residues are missing from the
    # middle of it (see region_break): also known in advance, also final. ``breaks`` is worked
    # out once for the whole run, since the numbering is the same in every model.
    if breaks is None:
        breaks = numbering_breaks(structure)
    for domain in structure.idrs():
        if kept_as_input(structure, domain.span, min_length, breaks):
            domain.placed = True

    # BUILD ORDER, and it is deliberate: loops, then connecting IDRs, then terminal IDRs.
    #
    # The ordering follows how constrained each region is. A loop is pinned at both ends inside
    # a single folded domain, so it has the least freedom and must be satisfied first. A
    # connecting IDR is pinned at both ends but between two domains that have already been
    # positioned to accommodate it. A terminal IDR is free at one end and can go almost
    # anywhere, so it is built last, into whatever space remains.
    #
    # Building in residue order instead -- which an earlier version of this pipeline did --
    # lets a floppy terminal tail occupy space that a tightly constrained loop then cannot
    # avoid.
    loops: list[tuple[Domain, int, Span]] = [
        (domain, index, loop)
        for domain in structure.folded_domains()
        for index, loop in enumerate(domain.loops)
    ]
    idrs = structure.idrs()
    connecting = [d for d in idrs if not d.span.is_terminal]
    terminal = [d for d in idrs if d.span.is_terminal]

    # Built with the walk engine whatever the caller asked for -- see _loop_engine.
    loops_engine = engine if isinstance(engine, SelfAvoidingWalk) else _loop_engine()

    # Every region's build is wrapped in a thunk and kept, so the repair pass below can re-run
    # one with exactly the arguments it was first given rather than a second copy of them that
    # could drift. Loops and IDRs go into one list, in build order, because the repair pass has
    # to reason across the boundary: loops are built before every IDR, so a rebuilt loop can end
    # up sitting on the input coordinates of an IDR that fails later.
    attempts: list[_RegionAttempt] = []

    # Loops still to be attempted in this model. Their input atoms sit inside folded domains,
    # which are obstacles from the outset, but they are about to be replaced -- so until a
    # loop's own turn they are kept OUT of every other region's obstacle set. Each loop leaves
    # this list as it is attempted: built, it is avoided at its new coordinates; failed, at the
    # input ones it keeps. A loop that is not going to be attempted at all never enters it.
    pending_loops: list[Span] = [
        loop
        for _parent, _index, loop in loops
        if not kept_as_input(structure, loop, min_length, breaks)
    ]

    # Where the pinned end residues of every region still to be attempted will go: obstacles to
    # every OTHER region until that one's turn, when its own residues take their place (or, if
    # it fails, its input atoms stay and the sites are moot). See _obstacles_for_span.
    #
    # KNOWN LIMIT. What is reserved is the pin's SITE, not the room its neighbour needs. A pin
    # hemmed in by its own folded domain can be left with nowhere to put the next residue once
    # a region built earlier passes close by, and then the walk from it fails at its first
    # residue and the pin is given up. MEASURED: 1 region in 315 rebuilds (nine structures,
    # seven modes, five seeds; 4,865 pins), the 112-residue tail of the yeast mediator
    # fixture, chain C 970-1081 at seed 0. 5% of the directions from its pin are clear of the
    # input's own atoms, and residues 140-141 of chain B, built before it, take what is left:
    # with those two alpha carbons taken out of its obstacles the walk from the pin succeeds
    # 10 times in 10, and with them 0 in 10, with or without the pin's backbone window. The
    # region is still built, unpinned, and says so.
    sites: dict[Span, np.ndarray] = {}
    if close_backbone_seams:
        for span in [*pending_loops, *(d.span for d in idrs)]:
            if not kept_as_input(structure, span, min_length, breaks):
                found = _pin_sites(structure, span)
                if found.shape[0]:
                    sites[span] = found

    def reserved_for(span: Span) -> np.ndarray | None:
        sites.pop(span, None)
        return np.vstack(list(sites.values())) if sites else None

    def loop_attempt(parent: Domain, loop_index: int, loop: Span) -> _RegionAttempt:
        def run() -> RegionOutcome:
            if loop in pending_loops:
                pending_loops.remove(loop)
            return _build_region(
                structure,
                span=loop,
                sequence=structure.sequence[loop.slice],
                # A loop gets NO dimension prediction. Its span is dictated by the folded
                # domain it bridges: the two anchors are fixed atoms of a domain that is not
                # ours to move, so the distance is already decided. Predicting an end-to-end
                # distance here and then failing to achieve it would be inventing a constraint
                # the geometry has already settled.
                target=None,
                model=model,
                rng=rng,
                engine=loops_engine,
                min_length=min_length,
                label=f"loop in FD {parent.span.start + 1}-{parent.span.stop}",
                close_backbone_seams=close_backbone_seams,
                breaks=breaks,
                pending=tuple(pending_loops),
                reserved=reserved_for(loop),
            )

        def record(outcome: RegionOutcome) -> None:
            # Record success per loop. Without this, a loop that failed to build would still
            # have its side chains stripped and its inherited geometry attributed to DODO.
            if outcome.built:
                parent.rebuilt_loops.add(loop_index)

        return _RegionAttempt(span=loop, run=run, record=record)

    def idr_attempt(domain: Domain) -> _RegionAttempt:
        drawn = model_targets.get(
            (
                structure.chains[int(structure.chain_index[domain.span.start])].chain_id,
                domain.span.start,
                domain.span.stop,
            )
        )

        def run() -> RegionOutcome:
            return _build_region(
                structure,
                span=domain.span,
                sequence=domain.sequence,
                # No prediction for a region that is not going to be built: it would be a
                # predictor call whose answer nothing reads.
                target=target_dimensions(domain.sequence, mode=mode)
                if not kept_as_input(structure, domain.span, min_length, breaks)
                else None,
                requested_override=float(drawn[model - 1]) if drawn is not None else None,
                model=model,
                rng=rng,
                engine=engine,
                min_length=min_length,
                label="connecting IDR" if not domain.span.is_terminal else "terminal IDR",
                close_backbone_seams=close_backbone_seams,
                domain=domain,
                breaks=breaks,
                pending=tuple(pending_loops),
                reserved=reserved_for(domain.span),
            )

        def record(_outcome: RegionOutcome) -> None:
            # Placed whatever happened. On success _build_region has already set it; on failure
            # or a skip the region keeps its input coordinates, and nothing will move them
            # again -- so it is final, and every region built after this one must avoid it.
            # Leaving a failed region out of the obstacle set is how AF-O14683-F1 ended up with
            # a rebuilt alpha carbon 1.27 A from an atom of the region that had just failed
            # beside it.
            domain.placed = True

        return _RegionAttempt(span=domain.span, run=run, record=record)

    attempts.extend(loop_attempt(parent, index, loop) for parent, index, loop in loops)
    attempts.extend(idr_attempt(domain) for domain in connecting + terminal)

    for attempt in attempts:
        outcome = attempt.run()
        attempt.record(outcome)
        attempt.built = outcome.built
        attempt.outcome_index = len(outcomes)
        outcomes.append(outcome)
        if on_region_done is not None:
            on_region_done(len(attempt.span))

    _repair_forward_contacts(structure, attempts=attempts, outcomes=outcomes)
    return outcomes


@dataclass(slots=True)
class _RegionAttempt:
    """One region's build, retained so the repair pass can re-run it identically."""

    span: Span
    #: Re-runs the build with exactly the arguments it was first given.
    run: Callable[[], RegionOutcome]
    #: Per-kind bookkeeping for an outcome: a loop records itself among its parent's rebuilt
    #: loops on success; an IDR marks itself placed either way.
    record: Callable[[RegionOutcome], None]
    built: bool = False
    #: Index in the outcomes list, so a retry can replace the verdict in place.
    outcome_index: int = -1


def _repair_forward_contacts(
    structure: Structure,
    *,
    attempts: list[_RegionAttempt],
    outcomes: list[RegionOutcome],
) -> None:
    """Rebuild any region that was built before a region whose build then failed beside it.

    The obstacle set can only contain geometry that is already final, so a region built early
    cannot avoid a region built later. That is harmless when the later region is itself rebuilt
    -- it had this one in its own obstacle set and avoided it. It is NOT harmless when the later
    region's build FAILS: the failed region keeps its input coordinates, nothing will move them
    again, and the region built earlier was never given the chance to avoid them. Measured on
    ``tests/data/structures/testing_translation.pdb``, whose 280-residue terminal IDR fails on a
    broken input chain, the connecting IDR built before it landed 1.37-2.79 A from it (input
    4.32 A) on every seed, in output the report called clean.

    A length skip cannot reach here -- those are marked placed before anything is built, so they
    were in the obstacle set all along. This is only for failures, which cannot be known in
    advance. ``attempts`` spans loops and IDRs in one build-ordered list because the same
    exposure crosses that boundary: loops are built before every IDR, so a rebuilt loop can sit
    on the input coordinates of an IDR that fails later.

    The repair is one retry per affected region, and by this point EVERY region is final, so the
    retry is strictly better informed than the original build: it avoids the whole structure. A
    retry that fails changes nothing (:func:`_build_region` writes no coordinates unless it
    succeeds), so the region keeps its first conformer and the contact is disclosed on its
    outcome instead of being written silently.
    """
    from scipy.spatial import cKDTree

    if all(attempt.built for attempt in attempts):
        return

    for position, attempt in enumerate(attempts):
        if not attempt.built:
            continue
        later = [other for other in attempts[position + 1 :] if not other.built]
        if not later:
            continue
        # Every atom of a region that kept its input coordinates survives into the output --
        # nothing of it is doomed, since _doomed_atom_mask only covers geometry DODO generated
        # -- so the whole span is a real obstacle, exactly as _obstacles_for_span would offer it.
        obstacles = np.vstack(
            [
                structure.xyz[structure.atom_slice_for_residues(other.span.start, other.span.stop)]
                for other in later
            ]
        )
        # The region's alpha carbons are the only atoms of it that survive into the output, and
        # the clash rule the engine applies during growth is CA-to-obstacle -- so this measures
        # exactly what the build would have measured had the obstacle been available.
        mine = structure.ca_xyz[attempt.span.slice]
        if float(cKDTree(obstacles).query(mine)[0].min()) >= CA_CLASH_DISTANCE:
            continue

        retried = attempt.run()
        attempt.record(retried)
        if retried.built:
            outcomes[attempt.outcome_index] = retried
            continue
        # The retry could not avoid it either. Keep the original conformer and say so.
        original = outcomes[attempt.outcome_index]
        residues = ", ".join(f"{other.span.start + 1}-{other.span.stop}" for other in later)
        outcomes[attempt.outcome_index] = replace(
            original,
            unresolved_contact=True,
            reason=_join_reasons(
                original.reason,
                f"built before region(s) {residues}, whose build then failed, so this region "
                f"could not avoid them; rebuilding it against them did not succeed either "
                f"({retried.reason}). It sits closer than the clash distance to input "
                f"coordinates that were kept",
            ),
        )


def _join_reasons(first: str | None, second: str) -> str:
    """Combine two outcome reasons without letting either be lost."""
    return second if not first else f"{first}; {second}"


def rebuild(
    source: str | Path | Structure,
    *,
    mode: str = DEFAULT_MODE,
    n_models: int = 1,
    strategy: Strategy | str = Strategy.AUTO,
    engine: str = "walk",
    backbone: bool = True,
    min_length: int = MIN_IDR_LENGTH,
    fasta: str | Path | None = None,
    sequences: Mapping[str, str] | None = None,
    fill_missing: bool = False,
    units: str | Sequence[Sequence[Any]] = "auto",
    lock_intra_chain_interfaces: bool = False,
    interface_contact_radius: float = INTERFACE_CONTACT_RADIUS,
    interface_min_residue_pairs: int = INTERFACE_MIN_RESIDUE_PAIRS,
    seed: int | None = None,
    progress: bool | None = None,
) -> RebuildReport:
    """Rebuild the disordered regions of a structure.

    Parameters
    ----------
    source
        Path to a PDB or mmCIF file, or an already-parsed :class:`~dodo.structure.Structure`.
    mode
        Named build mode. A multiplier on the predicted end-to-end distance:
        ``super_compact``, ``compact``, ``normal``/``predicted``, ``expanded``,
        ``super_expanded``, ``max_expansion``.

        A region with a free end is steered to its target, not built to it exactly. Where its
        other end is pinned to a folded residue -- the ordinary case -- it is held to within 2%
        of the target, and to :data:`~dodo.engines.walk.END_TO_END_TOLERANCE_FRACTION` (10%)
        where it cannot be brought that close; one with nothing to pin against is held to the
        10%. MEASURED over the 60 such regions of the three test fixtures (dnmt3a, arf19,
        p300) at seeds 0-11, whole region against what was asked: 0.85% off at the median,
        1.62% at the 90th percentile and 1.98% at the worst. A target that cannot be met where
        the region is costs the accuracy and not the region: it is still built, and
        :meth:`RebuildReport.summary` names any region that finished more than 5% from its
        target.

        A region between two fixed anchors is not steered at all -- its span follows from
        where the anchors sit -- and is reported as a span rather than scored against a target;
        see :attr:`RegionOutcome.steered`. A region of fewer than five residues is too short
        for a prediction to mean anything, and takes its target from chain geometry instead
        (:data:`~dodo.construct.dimensions.MIN_PREDICTED_LENGTH`).
    n_models
        Number of independent conformers to generate. The folded domains are repositioned
        ONCE, before any model is built, and are identical in every model, so that flicking
        between models shows the disordered regions move and nothing else. (dnmt3a, seed 0:
        its second folded domain ends 117 A from where the input had it, centre to centre, in
        each of three models.) Each model draws its own end-to-end target for every region
        with a free end, from the distribution around the predicted mean, so those genuinely
        differ. A region between two folded domains has its ends pinned by them in every
        model, so its span is the same to a few tenths of an Angstrom and only its path
        differs.
    strategy
        How to identify regions. See :class:`~dodo.regions.identify.Strategy`.
    engine
        ``"walk"``. Only the walk engine ships in this release.
    backbone
        Place N, C and O on the rebuilt regions, from the alpha carbons alone, then refine.
        **On by default; pass ``backbone=False`` for alpha-carbon-only output.** Folded domains are
        untouched either way: they keep every atom they arrived with, and only regions DODO
        generated gain a backbone.

        The alpha carbons do not depend on this. Either way, where a rebuilt region meets a
        residue that has its backbone atoms, the region's end residue is PLACED from them
        rather than sampled -- exactly, after such a residue; on the small circle its N and CA
        allow, before one (:mod:`dodo.construct.seams`) -- so that a peptide with real geometry
        can be built across the seam. :attr:`RegionOutcome.pinned` says which ends were.

        Every bond inside a rebuilt residue is exact by construction. How close the placed
        atoms come to real ones is measured, and held, in ``tests/unit/test_backbone_table.py``
        on all-atom simulation frames the tables were not built from: after refinement,
        interior N within 0.137 A and C within 0.175 A on average. The tables, and what they
        are keyed on, are documented in :mod:`dodo.construct.ca_backbone`.

        Seams are built, not repaired. The pinned end residue and the folded residue beside it
        share a peptide whose geometry is settled before the walk starts, and the walk is told
        which way the pinned residue's own N or C points, so that the residue it places next
        leaves room for a real N-CA-C angle. Every seam is then measured as written -- its C-N
        bond, the bond angle either side of it, omega and the O...N contact -- and one outside
        tolerance on any of them is listed on :attr:`RebuildReport.backbone_seams` with what
        is off (:class:`~dodo.construct.ca_backbone.SeamStrain`) and counted by measure in
        :meth:`RebuildReport.summary`. On the three test fixtures at seeds 1-4, none of 84
        seams is. A region that could only be built with a pin given up
        (:attr:`RegionOutcome.unpinned`) has a seam nothing guarantees, and its outcome and
        the summary say so.

        What the pass leaves too close is reported as well: the pairs of atoms
        ``dodo validate`` will flag that touch a rebuilt residue, per model on
        :attr:`RebuildReport.backbone_contacts` and in one line of the summary. Most are
        between rebuilt residues whose alpha carbons the walk placed 3.2-3.7 A apart, where no
        turn of the peptide planes clears them. They do not change :attr:`RebuildReport.ok`.
    min_length
        Shortest region worth rebuilding. Shorter ones keep their input coordinates -- carried
        along rigidly if the folded domain they are bonded to is repositioned -- and are listed
        under :attr:`RebuildReport.skipped`, not as failures.
    fasta
        Path to a FASTA file giving the **full-length** sequence of each chain. Any residue the
        reference says is there and the structure does not model is treated as disordered,
        inserted, and rebuilt -- which is what makes a crystal or cryo-EM structure usable,
        since what those files leave out is very often the disordered region DODO exists to
        rebuild. Headers may name chains the way the RCSB does
        (``|Chains A[auth X], B[auth Y]|``) or simply as ``>X``; a chain the headers do not name
        is matched on its sequence instead. See :mod:`dodo.io.fasta`.
    sequences
        Chain id to full-length sequence, as an alternative to ``fasta``. Takes precedence for
        the chains it names.
    fill_missing
        For chains that neither ``fasta`` nor ``sequences`` covers, fall back to the deposited
        sequence the file itself declares -- ``SEQRES`` in a PDB, ``_entity_poly`` in an mmCIF.
        **Off by default**, because turning it on changes what DODO builds for any file with a
        ``SEQRES`` record, which is most experimental structures.
    units
        Which folded domains must move together -- see :mod:`dodo.construct.assembly`. This is
        what makes a multi-chain complex come out intact, and the real decision behind it is
        whether the arrangement of the folded domains is a guess DODO may improve on or a
        measurement it must not touch.

        ``"predicted"``
            An AlphaFold model. Its inter-domain arrangement across a long linker is arbitrary
            -- that is the premise DODO rests on -- so folded domains joined by a linker are
            repositioned to the linker's predicted end-to-end distance. Domains in contact
            **across chains** still move as one rigid body, so a predicted complex stays a
            complex.
        ``"experimental"``
            A crystal or cryo-EM structure. Everything the file models is a measurement, so
            **nothing that arrived with coordinates moves or is rebuilt at all**: the only
            residues built are the ones filled in from ``fasta`` or ``sequences``. A file with
            nothing missing comes back unchanged, and the notes say so.
        ``"chains"``
            Hold every chain rigid -- no folded domain is repositioned, within a chain or
            across an interface -- but still rebuild the regions identified as disordered,
            observed or not. The middle ground for a structure whose domain arrangement is to
            be trusted and whose disordered regions are not.
        ``"auto"`` (the default)
            Choose between ``"predicted"`` and ``"experimental"`` from the file. A declared
            experimental method (``EXPDTA``, or mmCIF ``_exptl.method``) means experimental;
            so does having had residues filled in from a reference; and so does numbering that
            skips residues across a gap the chain cannot bridge, which says residues are
            missing even when no reference was given to say which. AlphaFold DB models and
            AlphaFold 3 server output declare no method and are complete, so they resolve to
            ``"predicted"``. The resolution is always written into
            :attr:`RebuildReport.notes`.
        ``"none"``
            The low-level escape hatch: covalent rules only, which is what DODO did before
            rigid units existed.

        A sequence names the units explicitly instead, each as ``(chain_id, residue_number)``
        pairs::

            units=[[("A", 300), ("B", 1200)], [("A", 700)]]

        On a single chain, ``"predicted"`` and ``"none"`` both give one unit per folded domain,
        so single-chain output is unaffected by any of this.
    lock_intra_chain_interfaces
        Also hold together two folded domains of the *same* chain that are in contact. Off by
        default: that arrangement is exactly what folded-domain repositioning exists to
        re-sample, and locking it would change the behaviour validated over 23,587 single-chain
        structures.
    interface_contact_radius, interface_min_residue_pairs
        The contact definition and the locking threshold. See
        :data:`~dodo.constants.INTERFACE_MIN_RESIDUE_PAIRS` for why the default errs toward
        locking.
    seed
        Seed for reproducibility: a non-negative integer, or ``None`` for a fresh random
        stream. With a fixed seed the output is bit-identical.
    progress
        Show a progress bar on stderr. ``None`` (the default) shows one when stderr is a terminal
        and stays silent otherwise, so piped output and log files do not fill with carriage
        returns. ``False`` disables it outright.

        Weighted by residues rather than by regions: region lengths span two orders of magnitude
        -- on p300 they run from 10 to 583 -- so a bar advancing once per region would appear
        stuck through the only part that takes real time.

    Returns
    -------
    RebuildReport
        The models, the region assignments, and a per-region outcome for each. Check
        :attr:`RebuildReport.ok` or :attr:`RebuildReport.failures`.

    Examples
    --------
    >>> report = rebuild("AF-P04637-F1-model_v6.pdb", mode="expanded")  # doctest: +SKIP
    >>> print(report.summary())                                        # doctest: +SKIP
    >>> write_pdb(report.models, "p53_dodo.pdb")                       # doctest: +SKIP
    """
    from ..io import read_structure

    if n_models < 1:
        raise InvalidParameterError(f"n_models must be at least 1, got {n_models}.")
    _check_seed(seed)

    # The tracker is created FIRST, before the file is even opened, because reading it is one of
    # the stages worth reporting: a 597 MB assembly spends over two minutes in the reader, and
    # the bar used to be created afterwards, so that whole wait was silent.
    tracker = _progress_bar(progress)

    if isinstance(source, Structure):
        original = source
    else:
        tracker.stage(f"reading {Path(source).name}", unit="records")
        original = read_structure(source, on_progress=tracker.batched(20_000))
    report = RebuildReport()
    # What the backbone pass returned for each model, for _note_backbone_shortfalls.
    backbones: list[tuple[int, BackboneResult]] = []
    report.notes.extend(original.notes)

    rng = np.random.default_rng(seed)

    # Regions are assigned ONCE, here, on the input geometry, and everything downstream carries
    # them by copy. Assigning before the unmodelled residues are inserted is deliberate: an
    # inserted residue's placeholder alpha carbon is fiction, and burial is scored from
    # coordinates, so letting the placeholders be scored would let fiction decide which residues
    # are folded. See dodo.construct.unmodelled.
    base = original.copy()
    tracker.stage("identifying regions", total=len(base.chains), unit="chains")
    base_assignments = assign_regions(base, strategy=strategy, on_chain_done=tracker.advance)

    reference = _reference_sequences(base, fasta=fasta, sequences=sequences, report=report)
    if reference or fill_missing:
        tracker.stage("filling in unmodelled residues", total=len(base.chains), unit="chains")
        base, base_assignments = _insert_reference_residues(
            base,
            base_assignments,
            reference=reference,
            fill_missing=fill_missing,
            report=report,
            on_chain_done=tracker.advance,
        )
    report.assignments = base_assignments
    report.notes.extend(_per_chain_notes(base_assignments))

    # STEP 3, done ONCE for the whole run: move the folded domains so each linker's flanking
    # anchors sit at its predicted end-to-end distance.
    #
    # Without this the linker is built into whatever gap AlphaFold happened to leave, which is
    # essentially arbitrary. Measured on real models, AlphaFold packs domains 2-3.6x CLOSER
    # than the linkers between them predict (p300's 151-residue linker: a 26.1 A gap against a
    # 94.9 A prediction), because it has no way to know where to put domains joined by a long
    # disordered region. Building into that gap gives a compact blob wedged between domains.
    #
    # ONCE, not per model, and that is deliberate. The multi-model output exists so a viewer can
    # flick between conformers and see the disordered regions move; if the folded domains were
    # re-placed for every model they would jump around between frames, which looks wrong and
    # destroys the illusion. So the domain arrangement is shared and only the disordered regions
    # differ -- which also means a connecting IDR's end-to-end distance is fixed by its anchors
    # across all models (its path varies, its span cannot), while a terminal IDR is free and
    # does scatter.
    # The mode has to be settled before the units are, because "experimental" changes what
    # counts as a region at all -- see hold_observed_residues.
    resolved_units, base_assignments = _prepare_unit_mode(
        base, base_assignments, units=units, report=report
    )
    report.assignments = base_assignments

    # Breaks in the numbering that the geometry confirms: residues the file does not contain.
    # Found once, here, on the final residue set, and handed to everything that has to agree on
    # which regions are left alone because of them.
    breaks = numbering_breaks(base)
    if breaks and not (
        isinstance(resolved_units, str) and resolved_units.lower() == "experimental"
    ):
        # Under "experimental" nothing observed is rebuilt, so no region can span a break and
        # there is nothing to add to what the units note already says.
        shown = "; ".join(str(found) for found in breaks[:5])
        more = f"; and {len(breaks) - 5} more" if len(breaks) > 5 else ""
        report.notes.append(
            f"{len(breaks)} break(s) in the chain, where residues are missing from the file: "
            f"{shown}{more}. A region containing one is not rebuilt -- building it as one chain "
            f"would bond the two sides of the gap -- and keeps its input coordinates, moving "
            f"with the folded domain it is attached to. Supply the full-length sequence "
            f"(fasta= or sequences=) to build the missing residues."
        )

    # Draw every model's end-to-end target for every region BEFORE building anything.
    #
    # A predicted end-to-end distance is the MEAN of a distribution, so an ensemble of models
    # must scatter around it -- otherwise the "pseudo-trajectory" is one conformation repeated,
    # which is what v1 shipped. The draws have to happen in a single call per region because
    # the sampler deliberately returns the mean exactly when asked for one conformer (a
    # single-model run should hit the target, not a random draw from around it).
    #
    # Only regions with a free end are scattered. An interior region with both anchors fixed
    # has its end-to-end distance *determined* by the anchor separation; there is nothing to
    # sample, and its models differ in path rather than in span.
    #
    # AFTER the unit mode is settled, and that order is load-bearing: "experimental" re-tiles
    # every chain, and the draws are keyed on the region's span. Drawn before, they were keyed
    # on regions that no longer existed -- measured on the 7R5J subset, 8 targets drawn and none
    # used, so a 2,465-residue terminal region was steered to 331.2 A in every one of 4 models.
    # No random number is consumed between the two positions, so a run that was never re-tiled
    # draws exactly what it always did.
    model_targets: dict[tuple[str, int, int], np.ndarray] = {}
    if n_models > 1:
        from ..engines.walk import sample_end_to_end_targets

        for assignment in base_assignments:
            for domain in assignment.domains:
                if domain.kind is not DomainKind.IDR or not domain.span.is_terminal:
                    continue
                if kept_as_input(base, domain.span, min_length, breaks):
                    continue
                sequence = domain.sequence
                target = target_dimensions(sequence, mode=mode)
                mean = target.end_to_end
                ceiling = 0.95 * (len(sequence) - 1) * CA_CA_BOND_LENGTH
                low = max(CA_CA_BOND_LENGTH, target.min_achievable, 0.15 * mean)
                high = min(ceiling, 3.0 * mean)
                if not low < high:
                    # One or two residues have a single possible end-to-end distance, so there
                    # is no distribution to draw from; every model takes that distance.
                    continue
                model_targets[(assignment.chain_id, domain.span.start, domain.span.stop)] = (
                    sample_end_to_end_targets(mean, n_models, rng, low=low, high=high)
                )

    tracker.stage("finding rigid units", unit="domain pairs")
    assembly = _resolve_units(
        base,
        resolved_units,
        min_length=min_length,
        lock_intra_chain_interfaces=lock_intra_chain_interfaces,
        contact_radius=interface_contact_radius,
        min_residue_pairs=interface_min_residue_pairs,
        report=report,
        on_progress=tracker.batched(200),
    )
    # Linkers and units in one stage, because the split is invisible to a user and the linkers
    # are where the time goes: each one costs a dimension prediction. A stage totalled on units
    # alone shows "0/1" and freezes for a minute on an assembly that resolves to a single unit.
    n_linkers = sum(
        1
        for assignment in base_assignments
        for domain in assignment.domains
        if domain.kind is DomainKind.IDR and not domain.span.is_terminal
    )
    tracker.stage(
        "positioning folded domains",
        total=max(len(assembly.units) + n_linkers, 1),
        unit="steps",
    )
    placement = reposition_folded_domains(
        base,
        mode=mode,
        rng=rng,
        assembly=assembly,
        on_unit_done=tracker.advance,
        on_linker_done=tracker.advance,
    )
    report.placements.extend(placement.placements)
    report.units.extend(placement.units)
    report.linkers.extend(placement.linkers)
    report.interfaces.extend(placement.interfaces)
    report.notes.extend(placement.notes)
    for clashing in placement.clashing:
        report.notes.append(str(clashing))

    # Total work for the progress bar: every region every model will attempt, weighted by length.
    # Counted from the assignment rather than guessed, so the bar cannot overrun or stop short.
    rebuildable = sum(
        len(span)
        for assignment in base_assignments
        for domain in assignment.domains
        for span in ([domain.span] if domain.kind is DomainKind.IDR else list(domain.loops))
    )
    # Twice per residue when a backbone is requested: once to place the alpha carbons and once to
    # place N, C and O on them. Counting only the first left the bar at 100% while the backbone pass
    # ran on, which on p300 was most of the wait with no indication anything was still happening.
    total_work = n_models * rebuildable * (2 if backbone else 1)
    tracker.stage("rebuilding", total=max(total_work, 1), unit="res")
    # One engine for the whole run, so a per-sequence cache inside it survives across models.
    engine_instance = _make_engine(engine)

    for model_number in range(1, n_models + 1):
        # Each model starts from the REPOSITIONED coordinates, so every model shares one domain
        # arrangement and a failed region in one cannot contaminate the next.
        # Regions are NOT re-assigned here. They were assigned once on the input geometry and
        # carried through by copy(), which rebinds every Domain view to the new structure.
        #
        # Re-assigning would be wrong, not merely wasteful: the density metric reads the
        # coordinates, and repositioning has just moved the folded domains apart, which changes
        # their contact density and shifts the boundaries. Measured on p300, re-assigning after
        # repositioning moved a folded domain's bounds from 569-650 to 570-644 -- so the anchors
        # that drove the placement would no longer be the anchors used to build against it.
        working = base.copy()

        with warnings.catch_warnings():
            # The pipeline supplies outer anchors, so the engine's warning about missing ones
            # should not fire. Promote it to an error so a regression here is loud rather than
            # buried in a user's terminal.
            warnings.simplefilter("error", category=_junction_warning())
            builder = _rebuild_one_model
            outcomes = builder(
                working,
                model=model_number,
                mode=mode,
                engine=engine_instance,
                rng=rng,
                min_length=min_length,
                # A CA-only build must describe a trace that can receive a backbone later, and
                # ``backbone=`` promises to decorate rather than re-sample that trace. Pin the
                # seams in both modes so identical seeds keep identical alpha carbons.
                close_backbone_seams=True,
                model_targets=model_targets,
                on_region_done=tracker.advance,
                breaks=breaks,
            )
        report.outcomes.extend(outcomes)
        # Rebuilt regions are CA-only, so drop the atoms that did not move with them. This has to
        # happen BEFORE any backbone placement: it deletes every non-CA atom in a generated region,
        # which would otherwise take the N, C and O placed just below straight back out again.
        working, dropped = _drop_unbuilt_inserted(working)
        for chain_id, first, last in dropped:
            report.notes.append(
                f"model {model_number} chain {chain_id} residues {first}-{last}: inserted from "
                f"the reference sequence but not rebuilt, so they were left out of the output "
                f"rather than written as a placeholder."
            )
        final = _drop_non_ca_from_rebuilt(working)
        if backbone:
            from .ca_backbone import add_backbone_to_rebuilt

            # Labelled per region as well as advanced per region: the longest region on p300 is
            # 583 residues and takes a few seconds on its own, so without the label a single long
            # region looks identical to a stall.
            done = [0]

            def note(residues: int, _done: list[int] = done) -> None:
                _done[0] += 1
                tracker.describe(f"placing backbone (region {_done[0]})")
                tracker.advance(residues)

            tracker.describe("placing backbone")
            placed = add_backbone_to_rebuilt(final, on_region_done=note)
            final = placed.structure
            report.backbone_seams.extend(placed.strained_seams)
            backbones.append((model_number, placed))
            tracker.describe("rebuilding")
        report.models.append(final)
        report.model_numbers.append(model_number)
        tracker.next_model(model_number, n_models)

    tracker.close()
    _reconcile_ensemble_topology(report)
    _note_dimension_provenance(report)
    if backbone:
        _note_kernel_fallback(report)
        _note_backbone_shortfalls(report, backbones)
    flush_prediction_cache()
    return report


def _check_seed(seed: object) -> None:
    """Reject a seed numpy would refuse, as a :class:`~dodo.exceptions.DodoError`.

    ``numpy.random.default_rng`` raises a bare ``ValueError`` for a negative seed and a
    ``TypeError`` for a float or a string, from several frames inside numpy, which is what
    ``dodo rebuild --seed -5`` used to print.
    """
    if seed is None:
        return
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or int(seed) < 0:
        raise InvalidParameterError(
            f"seed must be a non-negative integer, or None for a fresh random stream; got {seed!r}."
        )


def _note_dimension_provenance(report: RebuildReport) -> None:
    """Repeat in the report anything unusual about how a region's dimensions were arrived at.

    A stand-in substituted for a non-standard residue, a fall back to the analytical estimate,
    a geometric target for a region too short to predict, a clamp: each is recorded on the
    region's :class:`~dodo.construct.dimensions.DimensionTarget`, and a user reading the summary
    has to be able to see it without digging one out. Once per region, not once per model.
    """
    seen: set[tuple[str, tuple[int, int], str]] = set()
    for outcome in report.outcomes:
        if outcome.target is None:
            continue
        for note in outcome.target.notes:
            key = (outcome.chain_id, outcome.residues, note)
            if key in seen:
                continue
            seen.add(key)
            report.notes.append(
                f"chain {outcome.chain_id} residues {outcome.residues[0]}-{outcome.residues[1]}: "
                f"{note}."
            )


def _note_kernel_fallback(report: RebuildReport) -> None:
    """Say so when backbone refinement ran without its compiled kernel.

    The refinement falls back to pure numpy when the kernel cannot be imported, silently, so
    that a machine without numba can still rebuild. It is much slower there, and a rebuild that
    suddenly takes that much longer for no visible reason is exactly what a stray file
    shadowing a standard-library module once caused on the development machine. The reason is
    the one ``dodo add-backbone`` reports, from the same helper.
    """
    from .ca_trace import _kernel_unavailable_reason

    reason = _kernel_unavailable_reason()
    if reason is not None:
        report.notes.append(
            f"the compiled backbone-refinement kernel could not be loaded ({reason}), so "
            f"backbone refinement ran on the pure-numpy fallback, which is much slower."
        )


#: How many regions one of the backbone notes names before it says how many more there are.
_BACKBONE_NOTE_REGIONS: Final[int] = 5


def _note_backbone_shortfalls(
    report: RebuildReport, backbones: Sequence[tuple[int, BackboneResult]]
) -> None:
    """Say which regions the backbone pass refined the slow way, did not finish, or left bare.

    :func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt` returns all three, per region,
    and the pipeline used to keep only the strained seams. So a region refined on the numpy
    path because it overflowed one of the kernel's tables, one whose refinement stopped at the
    sweep limit, and one left as alpha carbons in a model that was asked for a backbone all
    looked like any other in the report.

    It also returns the contacts it finished with and did not clear, which go onto
    :attr:`RebuildReport.backbone_contacts` by model -- not into a note: the summary says
    them in one line of its own (:func:`_contact_summary`).

    A kernel that could not be loaded AT ALL is :func:`_note_kernel_fallback`'s to report, once
    and with the reason; every region falls back then, and listing them here would say the same
    thing a second time.
    """
    from .ca_trace import _kernel_unavailable_reason

    def where(model: int, structure: Structure, start: int, stop: int) -> str:
        chain = structure.chains[int(structure.chain_index[start])].chain_id
        first, last = int(structure.residue_number[start]), int(structure.residue_number[stop - 1])
        return f"model {model} chain {chain} residues {first}-{last}"

    def listed(entries: list[str]) -> str:
        shown = entries[:_BACKBONE_NOTE_REGIONS]
        more = len(entries) - len(shown)
        return "; ".join(shown) + (f"; and {more} more" if more else "")

    fallbacks: list[str] = []
    unconverged: list[str] = []
    unbuilt: list[str] = []
    for model, placed in backbones:
        structure = placed.structure
        if placed.contacts is not None:
            report.backbone_contacts[model] = placed.contacts
        fallbacks += [
            f"{where(model, structure, r.start, r.stop)} ({r.fallback_reason})"
            for r in placed.fallbacks
        ]
        unconverged += [
            f"{where(model, structure, r.start, r.stop)} ({r.sweeps} sweeps)"
            for r in placed.unconverged
        ]
        unbuilt += [
            f"{where(model, structure, u.start, u.stop)} ({u.reason})" for u in placed.unbuilt
        ]
    if fallbacks and _kernel_unavailable_reason() is None:
        report.notes.append(
            f"backbone refinement of {len(fallbacks)} region(s) ran on the pure-numpy fallback "
            f"although the compiled kernel was available, which is much slower: "
            f"{listed(fallbacks)}."
        )
    if unconverged:
        report.notes.append(
            f"backbone refinement of {len(unconverged)} region(s) stopped at its sweep limit "
            f"rather than because nothing was left to improve, so their backbone may be less "
            f"regular than the rest: {listed(unconverged)}."
        )
    if unbuilt:
        report.notes.append(
            f"{len(unbuilt)} rebuilt region(s) could not be given a backbone and are alpha "
            f"carbons only in the output: {listed(unbuilt)}."
        )


def _reference_sequences(
    structure: Structure,
    *,
    fasta: str | Path | None,
    sequences: Mapping[str, str] | None,
    report: RebuildReport,
) -> dict[str, str]:
    """Work out each chain's full-length reference sequence from what the caller supplied."""
    resolved: dict[str, str] = {}
    if fasta is not None:
        from ..io.fasta import match_chains, read_fasta

        records = read_fasta(fasta)
        by_id: dict[str, list[Chain]] = {}
        for chain in structure.chains:
            by_id.setdefault(chain.chain_id, []).append(chain)

        def numbers(chain: Chain) -> list[int]:
            # Where the chain's gaps are, so a chain with unmodelled loops can still be matched
            # on sequence: every stretch of consecutively numbered residues has to occur whole.
            listed: list[int] = structure.residue_number[chain.span.slice].tolist()
            return listed

        single = {chain_id: chains[0] for chain_id, chains in by_id.items() if len(chains) == 1}
        observed = {chain_id: chain.sequence for chain_id, chain in single.items()}
        numbering = {chain_id: numbers(chain) for chain_id, chain in single.items()}
        matched, notes = match_chains(records, observed.keys(), observed, numbering=numbering)
        # Two chains can share an ID -- a peptide written after its receptor under one letter,
        # or the copies of a homo-oligomer. A mapping keyed on the ID holds only one of them, so
        # whichever came last used to stand for both: measured with a 10-residue peptide after
        # a 258-residue domain, the domain's own record matched nothing, because it was tried
        # against the peptide. And a record cannot simply be given to the ID either, since it
        # is then offered to every chain of that ID: the same peptide was "completed" into a
        # second 263-residue copy of the domain. So each chain is matched on its own, and the
        # ID gets a reference only when all of its chains agree on which.
        for chain_id, chains in by_id.items():
            if len(chains) == 1:
                continue
            found = [
                match_chains(
                    records,
                    [chain_id],
                    {chain_id: chain.sequence},
                    numbering={chain_id: numbers(chain)},
                )[0].get(chain_id)
                for chain in chains
            ]
            if found[0] is not None and all(sequence == found[0] for sequence in found):
                matched[chain_id] = found[0]
                notes.append(
                    f"chain ID {chain_id} is used by {len(chains)} chains in this file; each "
                    f"matched the same FASTA record, which was used for all of them"
                )
            else:
                notes.append(
                    f"chain ID {chain_id} is used by {len(chains)} chains in this file, and the "
                    f"FASTA does not give them all the same record "
                    f"({sum(sequence is not None for sequence in found)} of {len(chains)} "
                    f"matched one), so no reference was assigned to that ID and those chains "
                    f"were left as-is. Give the chains distinct IDs to fill in their missing "
                    f"residues"
                )
        resolved.update(matched)
        report.notes.extend(notes)
    # An explicit mapping wins: the caller naming a chain outright is the least ambiguous thing
    # available, and it is how a user overrides a FASTA that matched the wrong record.
    resolved.update(sequences or {})
    return resolved


def _insert_reference_residues(
    structure: Structure,
    assignments: list[RegionAssignment],
    *,
    reference: Mapping[str, str],
    fill_missing: bool,
    report: RebuildReport,
    on_chain_done: Callable[[int], None] | None = None,
) -> tuple[Structure, list[RegionAssignment]]:
    """Apply the rebuild's missing-residue preprocessing and update its report."""
    filled, insertion = insert_unmodelled_residues(
        structure,
        reference,
        use_full_sequence=fill_missing,
        on_chain_done=on_chain_done,
    )
    report.insertions = insertion
    report.notes.extend(insertion.notes)
    if not insertion.n_inserted:
        return filled, assignments
    # The spliced regions are the real assignment now, so report those rather than the ones
    # identified before the chain was complete.
    return filled, _carried_assignments(
        filled,
        assignments,
        how=(
            "regions were identified on the observed residues, and the residues filled in "
            "from the reference sequence were then spliced into them"
        ),
    )


#: Chains a note of region identification names before the rest are counted.
_NOTE_CHAINS_NAMED: Final[int] = 8


def _per_chain_notes(assignments: Sequence[RegionAssignment]) -> list[str]:
    """Region identification's notes, each saying which chain -- or chains -- it is about.

    A note is written per chain and does not name it, which on one chain needs no saying and on
    a complex leaves a list of sentences nobody can place: the 29 chains of 6kn7 gave nine,
    several of them word for word the same. So with more than one chain each DISTINCT note is
    said once, with the chains it applies to in front; the first
    :data:`_NOTE_CHAINS_NAMED` are named and the rest counted. A single chain's notes are
    passed through as they were.
    """
    if len(assignments) <= 1:
        return [note for assignment in assignments for note in assignment.notes]
    chains: dict[str, list[str]] = {}
    for assignment in assignments:
        for note in assignment.notes:
            chains.setdefault(note, []).append(assignment.chain_id)
    said = []
    for note, ids in chains.items():
        named = ", ".join(ids[:_NOTE_CHAINS_NAMED])
        more = len(ids) - _NOTE_CHAINS_NAMED
        who = f"chain {named}" if len(ids) == 1 else f"chains {named}"
        said.append(f"{who}{f' and {more} more' if more > 0 else ''}: {note}")
    return said


def _carried_assignments(
    structure: Structure, previous: Sequence[RegionAssignment], *, how: str
) -> list[RegionAssignment]:
    """Report the regions now attached to ``structure``, keeping what was learned finding them.

    ``assign_regions(strategy=PRESET)`` is the way to wrap regions that are already attached,
    but it labels every chain "regions supplied by the caller; none were identified" -- true
    when a caller passes ``strategy="preset"``, and untrue here, where DODO identified the
    regions itself and then re-tiled them. So the notes are replaced: each chain keeps the notes
    from its real identification (a short folded stretch demoted, a fully disordered chain) and
    gains one sentence saying what was done to the tiling since.
    """
    earlier = {assignment.chain_id: assignment.notes for assignment in previous}
    carried = []
    for assignment in assign_regions(structure, strategy=Strategy.PRESET):
        kept = tuple(note for note in earlier.get(assignment.chain_id, ()) if note != how)
        carried.append(replace(assignment, notes=(*kept, how)))
    return carried


def _drop_unbuilt_inserted(structure: Structure) -> tuple[Structure, list[tuple[str, int, int]]]:
    """Remove inserted residues whose region was not rebuilt, and say which.

    An inserted residue has no observed coordinates -- only a placeholder on the straight line
    between its anchors. Every other region DODO fails to build keeps its input coordinates,
    which is honest because they came from the input; here there is nothing to keep, so writing
    the placeholder would mean writing a straight line and calling it a structure. The residues
    come back out and the report says which ones.
    """
    if not structure.inserted.any():
        return structure, []
    generated = np.zeros(structure.n_residues, dtype=bool)
    for domain in structure.domains:
        for span in domain.generated_spans():
            generated[span.slice] = True
    doomed = structure.inserted & ~generated
    if not doomed.any():
        return structure, []

    dropped: list[tuple[str, int, int]] = []
    padded = np.concatenate([[False], doomed, [False]])
    edges = np.flatnonzero(padded[1:] != padded[:-1])
    for start, stop in zip(edges[::2], edges[1::2], strict=True):
        chain = structure.chains[int(structure.chain_index[start])]
        dropped.append(
            (
                chain.chain_id,
                int(structure.residue_number[start]),
                int(structure.residue_number[stop - 1]),
            )
        )
    return structure.select_residues(~doomed), dropped


def _detect_input_kind(structure: Structure) -> tuple[str, str]:
    """Decide whether a structure is a measurement or a prediction, and say why.

    Two signals, and both are facts about the file rather than guesses about the science:

    1. **The file declares an experimental method** -- ``EXPDTA`` in a PDB, ``_exptl.method`` in
       an mmCIF. Measured across every fixture class present: AlphaFold DB models and AlphaFold 3
       server output declare nothing at all, while 6kn7 and 7R5J declare ELECTRON MICROSCOPY in
       both formats. ``THEORETICAL MODEL`` is filtered out upstream, in
       :func:`~dodo.structure.classify_experimental_method`.
    2. **Residues were filled in from a reference sequence.** A prediction models every residue
       it was given; having unmodelled residues at all is a property of an experiment.
    3. **The numbering skips residues across a gap the chain cannot bridge**
       (:func:`~dodo.construct.unmodelled.numbering_breaks`). The same fact as the second
       signal, read off the file instead of a reference: residues are missing.

    Any one means experimental. The decision is always written into the report, because a
    default that silently decides whether a user's domains may move is a default they need to be
    able to see and override.
    """
    if structure.experimental_method:
        return "experimental", (
            f"the file declares an experimental method ({structure.experimental_method}), so "
            f"the arrangement of its folded domains is a measurement and nothing that arrived "
            f"with coordinates is moved"
        )
    if bool(structure.inserted.any()):
        return "experimental", (
            "residues were filled in from a reference sequence, which only happens for a "
            "structure that did not model everything, so the coordinates it did model are "
            "treated as a measurement"
        )
    breaks = numbering_breaks(structure)
    if breaks:
        # A file that skips residue numbers between two alpha carbons too far apart to bond did
        # not model everything either -- it just did not come with a reference to say what. A
        # prediction never does that, and calling this one a prediction is what let a region be
        # rebuilt straight across the gap, with a peptide bond joining its two sides.
        shown = "; ".join(str(found) for found in breaks[:3])
        more = f"; and {len(breaks) - 3} more" if len(breaks) > 3 else ""
        return "experimental", (
            f"residues are missing from the file ({shown}{more}), so it is treated as a "
            f"structure that did not model everything: nothing that arrived with coordinates is "
            f"moved, and nothing is built across the gap. Supply the full-length sequence "
            f"(fasta= or sequences=) to build the missing residues"
        )
    return "predicted", (
        "the file declares no experimental method and nothing was missing from it, so it is "
        "treated as a prediction and folded domains joined by a linker may be repositioned"
    )


def _prepare_unit_mode(
    structure: Structure,
    assignments: list[RegionAssignment],
    *,
    units: str | Sequence[Sequence[Any]],
    report: RebuildReport,
) -> tuple[str | Sequence[Sequence[Any]], list[RegionAssignment]]:
    """Resolve unit mode and apply the experimental-input region policy."""
    resolved: str | Sequence[Sequence[Any]] = units
    if isinstance(units, str) and units.lower() == "auto":
        resolved, why = _detect_input_kind(structure)
        report.notes.append(f"units=auto resolved to {resolved!r}: {why}.")
    if isinstance(resolved, str) and resolved.lower() == "experimental":
        report.notes.extend(hold_observed_residues(structure))
        assignments = _carried_assignments(
            structure,
            assignments,
            how=(
                "regions follow from which residues the file models -- observed residues are "
                "held, residues filled in from a reference are rebuilt -- not from the "
                "folded/disordered call"
            ),
        )
    return resolved, assignments


def _resolve_units(
    structure: Structure,
    units: str | Sequence[Sequence[Any]],
    *,
    min_length: int,
    lock_intra_chain_interfaces: bool,
    contact_radius: float,
    min_residue_pairs: int,
    report: RebuildReport,
    on_progress: Callable[[int], None] | None = None,
) -> Assembly:
    """Turn the ``units=`` argument into an :class:`~dodo.construct.assembly.Assembly`."""
    if not isinstance(units, str):
        return units_from_spec(structure, units, min_length=min_length)
    named = units.lower()
    if named == "auto":
        # rebuild() resolves this earlier, because the answer changes what a region is. Kept for
        # a caller that reaches this function directly.
        named, why = _detect_input_kind(structure)
        report.notes.append(f"units=auto resolved to {named!r}: {why}.")
    if named not in _UNIT_MODES:
        raise InvalidParameterError(
            f"Unknown units={units!r}. Use 'auto', {sorted(_UNIT_MODES)}, or a sequence naming "
            f"the units explicitly."
        )
    lock_interfaces, lock_chains = _UNIT_MODES[named]
    return find_rigid_units(
        structure,
        min_length=min_length,
        contact_radius=contact_radius,
        min_residue_pairs=min_residue_pairs,
        lock_intra_chain_interfaces=lock_intra_chain_interfaces,
        lock_interfaces=lock_interfaces,
        lock_chains=lock_chains,
        on_progress=on_progress,
    )


def _reconcile_ensemble_topology(report: RebuildReport) -> None:
    """Keep the returned models writable as one multi-model file, and say what was dropped.

    A built region is reduced to alpha carbons (and given a backbone when asked) while a region
    that failed keeps every input atom -- so a region that builds in one model and fails in
    another gives frames whose atom records cannot share one multi-model file. Placement of an
    anchor-free region is stochastic per model, so this genuinely happens. The honest
    resolutions all lose something; this one keeps the largest group of models the writers
    would accept together (ties broken toward the earlier models) and records what was dropped
    in the notes, next to the per-model outcomes that say exactly which region failed. The
    alternatives were worse: writing failed at the very end with NOTHING saved, and
    fabricating atoms to even out the frames would put geometry in the output that DODO never
    built.

    Grouping uses the io layer's own frame-compatibility rule (every atom record, not just the
    atom count: two models can disagree on WHICH region failed and still have equal counts).
    A region that fails in EVERY model changes every frame the same way, stays consistent,
    and drops nothing.
    """
    from ..io.write import matching_topology

    models = report.models
    if len(models) < 2:
        return
    groups: list[list[int]] = []
    for index, model in enumerate(models):
        for group in groups:
            if matching_topology(models[group[0]], model):
                group.append(index)
                break
        else:
            groups.append([index])
    if len(groups) == 1:
        return
    kept = max(groups, key=lambda group: (len(group), -group[0]))
    numbers = report.model_numbers or list(range(1, len(models) + 1))
    dropped = [numbers[i] for i in range(len(models)) if i not in set(kept)]
    report.models = [models[i] for i in kept]
    report.model_numbers = [numbers[i] for i in kept]
    report.dropped_models.extend(dropped)
    renumbering = ", ".join(
        f"MODEL {position} = build model {numbers[i]}" for position, i in enumerate(kept, start=1)
    )
    report.notes.append(
        f"model(s) {', '.join(map(str, dropped))} were dropped from the returned models: a "
        f"region built in some models and failed in others, and such frames cannot share one "
        f"multi-model file. The per-model outcomes record which region diverged and why. The "
        f"surviving models are renumbered when written: {renumbering}."
    )


def _junction_warning() -> type[Warning]:
    """Return the engine's unconstrained-junction warning class, imported lazily."""
    from ..engines.walk import UnconstrainedJunctionWarning

    return UnconstrainedJunctionWarning


def build_from_sequence(
    sequence: str,
    *,
    mode: str = DEFAULT_MODE,
    n_models: int = 1,
    engine: str = "walk",
    backbone: bool = True,
    seed: int | None = None,
) -> RebuildReport:
    """Build coordinates for a disordered sequence with no input structure.

    The sequence-only path: there are no folded domains and no anchors, so the whole chain is
    generated as one free region steered toward its predicted dimensions.

    Parameters
    ----------
    sequence
        One-letter amino acid sequence.
    mode, n_models, engine, backbone, seed
        As for :func:`rebuild` (``backbone`` is on by default), with two differences that follow
        from there being no input structure. There are no folded domains and so no seams:
        :attr:`RebuildReport.backbone_seams` is always empty. And there is nothing to place the
        models against, so each is centred on its own centroid. Pairs of atoms the backbone
        pass leaves too close are reported exactly as for :func:`rebuild`, on
        :attr:`RebuildReport.backbone_contacts`: MEASURED on 60 models of a 300-residue
        sequence, 6 had any.

    Returns
    -------
    RebuildReport
        Models and outcomes, exactly as :func:`rebuild` returns.

    Examples
    --------
    >>> report = build_from_sequence("GSGSGSGSGSGSGSGSGSGS")  # doctest: +SKIP
    >>> write_pdb(report.models, "idr.pdb")                   # doctest: +SKIP
    """
    from ..constants import ONE_TO_THREE
    from ..engines.base import IDRRequest
    from ..engines.walk import SelfAvoidingWalk
    from ..structure import Span

    cleaned = sequence.strip().upper()
    if not cleaned.isalpha() or not cleaned:
        raise InvalidParameterError(
            f"sequence must be a non-empty string of one-letter amino acid codes, got {sequence!r}."
        )
    if n_models < 1:
        raise InvalidParameterError(f"n_models must be at least 1, got {n_models}.")
    if engine != "walk":
        raise InvalidParameterError(f"Unknown engine {engine!r}. Use 'walk'.")
    _check_seed(seed)

    n = len(cleaned)
    rng = np.random.default_rng(seed)
    walk = SelfAvoidingWalk()
    report = RebuildReport()
    # What the backbone pass returned for each model, for _note_backbone_shortfalls.
    backbones: list[tuple[int, BackboneResult]] = []

    target = target_dimensions(cleaned, mode=mode)
    request = IDRRequest(
        sequence=cleaned,
        n_residues=n,
        # A single residue has no end-to-end distance, and the engine wants a positive number
        # it then never uses for one: see the same placeholder in _generate_region.
        target_end_to_end=target.end_to_end if target.end_to_end > 0.0 else CA_CA_BOND_LENGTH,
        n_anchor_xyz=None,
        c_anchor_xyz=None,
        n_conformations=n_models,
    )
    result = walk.generate(request, obstacles=None, rng=rng)
    # The engine spreads an ensemble itself -- one end-to-end target per conformer -- and
    # reports what each conformer was held to. NaN where there is no such distance: a
    # one-residue region.
    held = result.held_to_end_to_end
    requested = held if held is not None and bool(np.all(np.isfinite(held))) else None

    for model_number in range(n_models):
        built = bool(result.success[model_number])
        coords = result.ca_coords[model_number]
        if built:
            # The walk builds a free region in its own frame with residue 0 at the origin, for
            # every conformer -- so without this, all models of an ensemble share one pinned
            # first CA and fan out from that point like a starburst. Centering each model on
            # its own centroid instead puts every model's centre of mass at the origin: the
            # ensemble occupies one region of space with no artificial common atom.
            coords = coords - coords.mean(axis=0)
            structure = Structure.from_atom_records(
                xyz=coords,
                atom_name=["CA"] * n,
                element=["C"] * n,
                residue_name=[ONE_TO_THREE.get(c, "UNK") for c in cleaned],
                residue_number=list(range(1, n + 1)),
                chain_id=["A"] * n,
                source=f"sequence ({n} residues)",
            )
            structure.chains[0].domains = [
                Domain(structure=structure, span=Span(0, n), kind=DomainKind.IDR, rebuilt=True)
            ]
            if backbone:
                from .ca_backbone import add_backbone_to_rebuilt

                # A from-sequence build is one all-IDR chain with no folded domains, so there is
                # no seam to strain; strained_seams is always empty here, but thread it through
                # for symmetry rather than assuming so.
                placed = add_backbone_to_rebuilt(structure)
                structure = placed.structure
                report.backbone_seams.extend(placed.strained_seams)
                backbones.append((model_number + 1, placed))
            report.models.append(structure)
            report.model_numbers.append(model_number + 1)

        report.outcomes.append(
            RegionOutcome(
                model=model_number + 1,
                chain_id="A",
                residues=(1, n),
                n_residues=n,
                built=built,
                target=target if built else None,
                achieved_end_to_end=(
                    float(np.linalg.norm(coords[-1] - coords[0])) if built else None
                ),
                # This model's own draw, not the ensemble mean it was drawn around. Printing
                # every model "against" the mean made a correct ensemble read as a row of
                # misses: 120.7 A against 61.0 A for a conformer steered to 120.
                requested_end_to_end=(
                    float(requested[model_number]) if built and requested is not None else None
                ),
                steered=n > 1,
                reason=None if built else "the engine reported failure for this conformer",
            )
        )

    _note_dimension_provenance(report)
    if backbone:
        _note_kernel_fallback(report)
        _note_backbone_shortfalls(report, backbones)
    flush_prediction_cache()
    return report
