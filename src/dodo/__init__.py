"""DODO: rebuild the disordered regions of predicted protein structures.

DODO takes a predicted structure -- typically from AlphaFold -- identifies its folded
domains, intrinsically disordered regions and loops, and rebuilds the disordered parts
so they adopt realistic polymer dimensions instead of AlphaFold's characteristic
extended spaghetti. The result is a structure that looks like what the protein actually
is, which matters for figures and presentations.

Quick start
-----------
>>> import dodo
>>> report = dodo.rebuild("AF-P04637-F1-model_v6.pdb")   # doctest: +SKIP
>>> dodo.write_pdb(report.models, "p53_dodo.pdb")        # doctest: +SKIP

Or from a sequence alone:

>>> report = dodo.build_from_sequence("MEEPQSDPSV...")   # doctest: +SKIP

Importing is cheap
------------------
This module resolves its submodules lazily (PEP 562 / Scientific Python SPEC 1). That
is not cosmetic: the optional prediction dependencies pull in torch, and eagerly
importing them made ``dodo --help`` pay several seconds of framework startup before
printing anything. Nothing heavy is imported until you touch an attribute that needs it.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

try:  # pragma: no cover - trivial, and depends on install state
    from ._version import __version__
except ImportError:  # pragma: no cover
    # Running from a source tree with no build metadata. Report something honest rather
    # than crashing on import, which is what the v1 layout did. Deliberately carries no
    # PEP 440 local version segment ("+unknown" and friends), because a local segment
    # makes a distribution unpublishable and this string can end up in one.
    __version__ = "0.0.0.dev0"

# Names resolved lazily on first access, mapped to the submodule that defines them.
_LAZY_ATTRS: dict[str, str] = {
    # Core data model
    "Structure": "dodo.structure",
    "Chain": "dodo.structure",
    "Domain": "dodo.structure",
    "DomainKind": "dodo.structure",
    "Span": "dodo.structure",
    # Exceptions
    "DodoError": "dodo.exceptions",
    "BuildError": "dodo.exceptions",
    "GeometryError": "dodo.exceptions",
    "RegionIdentificationError": "dodo.exceptions",
    "StructureFileError": "dodo.exceptions",
    "MissingDependencyError": "dodo.exceptions",
    # Structure I/O
    "read_structure": "dodo.io",
    "read_pdb": "dodo.io",
    "read_cif": "dodo.io",
    "write_pdb": "dodo.io",
    "write_structure": "dodo.io",
    "read_ensemble": "dodo.io",
    "read_xtc": "dodo.io",
    "write_xtc": "dodo.io",
    "fetch_alphafold": "dodo.io",
    "fetch_pdb": "dodo.io",
    "resolve_uniprot_accession": "dodo.io",
    # Region identification
    "assign_regions": "dodo.regions",
    # The granular-control entry points. assign_regions_from_spec lets a caller state the
    # regions outright, and Strategy.PRESET then makes rebuild() build exactly those --
    # which is what replaced v1's regions_dict= parameter.
    "assign_regions_from_spec": "dodo.regions",
    "reposition_folded_domains": "dodo.construct",
    # Rigid units: which folded domains must move together. The complex story.
    "find_rigid_units": "dodo.construct",
    "units_from_spec": "dodo.construct",
    "RigidUnit": "dodo.construct",
    "Assembly": "dodo.construct",
    "Strategy": "dodo.regions",
    "RegionAssignment": "dodo.regions",
    # Target dimensions
    "target_dimensions": "dodo.construct",
    "predict_end_to_end": "dodo.construct",
    "albatross_available": "dodo.construct",
    # End-to-end rebuilding
    "rebuild": "dodo.construct",
    "build_from_sequence": "dodo.construct",
    "RebuildReport": "dodo.construct",
    # Backbones for alpha-carbon-only models and trajectories: the backbone step on its own.
    "rebuild_backbone": "dodo.construct",
    "CATraceReport": "dodo.construct",
}

# Every public subpackage. geometry, validate and engines were missing, which made
# ``dodo.geometry`` succeed or fail depending on import ORDER: absent in a fresh interpreter,
# but present after ``dodo.construct``, because importing construct registers geometry as a side
# effect. An attribute that works only if you happened to touch something else first is worse
# than one that is cleanly absent -- readers file it as a bug, and rightly.
_LAZY_MODULES: tuple[str, ...] = (
    "constants",
    "construct",
    "engines",
    "exceptions",
    "geometry",
    "io",
    "regions",
    "structure",
    "validate",
)

if TYPE_CHECKING:
    # Give type checkers and IDEs the real thing; this branch never runs.
    from . import (
        constants,
        construct,
        engines,
        exceptions,
        geometry,
        io,
        regions,
        structure,
        validate,
    )
    from .construct import (
        Assembly,
        CATraceReport,
        RebuildReport,
        RigidUnit,
        albatross_available,
        build_from_sequence,
        find_rigid_units,
        predict_end_to_end,
        rebuild,
        rebuild_backbone,
        reposition_folded_domains,
        target_dimensions,
        units_from_spec,
    )
    from .exceptions import (
        BuildError,
        DodoError,
        GeometryError,
        MissingDependencyError,
        RegionIdentificationError,
        StructureFileError,
    )
    from .io import (
        fetch_alphafold,
        fetch_pdb,
        read_cif,
        read_ensemble,
        read_pdb,
        read_structure,
        read_xtc,
        resolve_uniprot_accession,
        write_pdb,
        write_structure,
        write_xtc,
    )
    from .regions import (
        RegionAssignment,
        Strategy,
        assign_regions,
        assign_regions_from_spec,
    )
    from .structure import Chain, Domain, DomainKind, Span, Structure


def __getattr__(name: str) -> Any:
    """Resolve submodules and re-exported names on first access (PEP 562)."""
    if name in _LAZY_MODULES:
        module = importlib.import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    if name in _LAZY_ATTRS:
        module = importlib.import_module(_LAZY_ATTRS[name])
        value = getattr(module, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    """Include lazily-resolved names in ``dir()`` and tab completion."""
    return sorted({*globals(), *_LAZY_MODULES, *_LAZY_ATTRS})


__all__ = [
    "__version__",
    *_LAZY_MODULES,
    *_LAZY_ATTRS,
]
