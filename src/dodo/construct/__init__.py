"""Structure rebuilding: target dimensions, IDRs, loops, domain placement, backbone.

:mod:`~dodo.construct.ca_trace` is the standalone entry for alpha-carbon-only models and their
trajectories: it runs the backbone step alone, on alpha carbons that stay where they are unless
no backbone can be built on them (:mod:`~dodo.construct.ca_adjust`).
"""

from __future__ import annotations

from .assembly import Assembly, Interface, RigidUnit, find_rigid_units, units_from_spec
from .backbone_refine import refine_backbone
from .ca_adjust import CAAdjustment, adjust_alpha_carbons
from .ca_backbone import add_backbone_to_rebuilt, backbone_from_ca
from .ca_trace import (
    CATrace,
    CATraceReport,
    TraceSegment,
    backbone_for_trace,
    prepare_ca_trace,
    rebuild_backbone,
)
from .dimensions import (
    DimensionTarget,
    albatross_available,
    predict_end_to_end,
    predict_radius_of_gyration,
    predict_scaling_exponent,
    target_dimensions,
)
from .pipeline import RebuildReport, RegionOutcome, build_from_sequence, rebuild
from .place import (
    DomainPlacement,
    LinkerOutcome,
    PlacementReport,
    UnitPlacement,
    reposition_folded_domains,
)

__all__ = [
    "Assembly",
    "CAAdjustment",
    "CATrace",
    "CATraceReport",
    "DimensionTarget",
    "DomainPlacement",
    "Interface",
    "LinkerOutcome",
    "PlacementReport",
    "RebuildReport",
    "RegionOutcome",
    "RigidUnit",
    "TraceSegment",
    "UnitPlacement",
    "add_backbone_to_rebuilt",
    "adjust_alpha_carbons",
    "albatross_available",
    "backbone_for_trace",
    "backbone_from_ca",
    "build_from_sequence",
    "find_rigid_units",
    "predict_end_to_end",
    "predict_radius_of_gyration",
    "predict_scaling_exponent",
    "prepare_ca_trace",
    "rebuild",
    "rebuild_backbone",
    "refine_backbone",
    "reposition_folded_domains",
    "target_dimensions",
    "units_from_spec",
]
