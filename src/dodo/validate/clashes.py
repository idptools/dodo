"""Steric clash detection for finished DODO structures.

What makes this hard is not finding close contacts -- a KD-tree does that in milliseconds
-- it is knowing which close contacts are *wrong*. A folded domain taken from a crystal
structure is full of atom pairs well inside any plausible clash cutoff: covalent bonds at
1.2-1.8 A, angle-fixed 1-3 pairs from 2.10 A, disulfides at 2.03 A, and every
secondary-structure hydrogen bond at 2.6-3.2 A. Measured on the fixtures in this
repository, a naive "flag everything closer than 3.2 A" check reports 210,335 pairs on the
6kn7 EM assembly and 361,957 across the four deposited and predicted fixtures, of which
146 are defects. A validator like that is worse than no validator, because the user learns
to ignore it.

Which close contacts are legitimate is decided by the **bond graph**, not by position in the
sequence. Two atoms are exempt when they are within three bonds of each other
(:data:`EXCLUDE_WITHIN_BONDS`), and for residues that have their atoms that is the whole rule.
It used to be wider: every pair of atoms between residues ``i`` and ``i + 1`` of a chain was
exempt, whatever the atoms were and whether or not the two residues were bonded at all. Both
halves of that were wrong. A carbonyl oxygen pressed 2.2 A into the next residue's carbonyl
carbon is four bonds away and is a collision, and it went unreported -- on arf19, dnmt3a
and p300 rebuilt at seed 0, before the builder was taught to avoid them, the wider rule hid
39, 12 and 77 such contacts. And "adjacent" was read off the residue index, so two complete
residues numbered 100 and 150, with nothing modelled in between, counted as neighbours:
dropped on top of each other they validated as clean in one chain and as a clash in two.

Position is still consulted in the one place there is no bond graph to consult. A residue
drawn as a lone alpha carbon has no bonds, yet it sits 3.8 A from each neighbour's alpha
carbon and about 2.4 A from the atoms it joins on to, so pairs involving it are exempt up to
``ca_exclude_within`` residues away -- counted along residues that are actually joined to
each other (:func:`_bonded_junctions`), never across a chain end or an unmodelled gap.

Each finding also says whose it is (:attr:`ClashViolation.provenance`). DODO moves a folded
domain as a rigid body, so a contact inside one is exactly the contact the input had, and
calling it DODO's would be as wrong as hiding it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Final, Literal

import numpy as np
from scipy.spatial import cKDTree

from ..constants import CA_CA_BOND_LENGTH, CA_CLASH_DISTANCE, CLASH_EXCLUDE_WITHIN_RESIDUES
from ..exceptions import EmptyStructureError, GeometryError
from ..structure import Structure
from ._common import (
    GENERATED_CODE,
    INPUT_CODE,
    checked_limit,
    contiguous_junctions,
    limited,
    residue_provenance,
    rigid_body_ids,
)
from .reference import BOND_CUTOFF, CA_CA_TRANS_LENGTH, RESIDUE_BONDS

__all__ = [
    "ALLOWED_OVERLAP",
    "DEFAULT_MAX_VIOLATIONS",
    "DEFAULT_VDW_RADIUS",
    "DISULFIDE_MAX_DISTANCE",
    "EXCLUDE_WITHIN_BONDS",
    "HBOND_ALLOWED_OVERLAP",
    "HEAVY_BOND_CUTOFF",
    "LARGE_ATOM_BOND_CUTOFF",
    "POLAR_ELEMENTS",
    "SKIPPED_ELEMENTS",
    "VDW_RADII",
    "ClashKind",
    "ClashProvenance",
    "ClashReport",
    "ClashViolation",
    "ca_only_residue_mask",
    "contact_limit",
    "covalent_bond_pairs",
    "validate_clashes",
]

#: Van der Waals radii in Angstroms, from Bondi (1964) *J. Phys. Chem.* 68:441, which is
#: the table crystallographic clash analysis has used ever since. Only the elements that
#: appear in protein structures are listed; anything else falls back to
#: :data:`DEFAULT_VDW_RADIUS`.
#:
#: These are radii, not limits. The limits this module applies are radius sums less a
#: measured allowed overlap -- see :func:`contact_limit`.
VDW_RADII: Final[dict[str, float]] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "SE": 1.90,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "ZN": 1.39,
    "MG": 1.73,
    "CA": 2.31,
    "FE": 2.00,
    "MN": 2.00,
    "NA": 2.27,
    "K": 2.75,
}

#: Radius used for an element not in :data:`VDW_RADII`, in Angstroms. Carbon's, because it
#: is the commonest protein element and the largest of the four that make up 99.9% of the
#: atoms in the fixtures. Guessing large here is the safe direction only for detection; it
#: is the unsafe direction for false positives, which is why the value is carbon's rather
#: than the largest in the table.
DEFAULT_VDW_RADIUS: Final[float] = 1.70

#: Elements treated as hydrogen-bond donors or acceptors for the purposes of the relaxed
#: limit in :func:`contact_limit`.
#:
#: Sulfur is deliberately NOT included even though it can weakly hydrogen bond. Measured
#: over the four deposited fixtures, sulfur does not need the allowance: the closest
#: non-bonded O-S contact is 2.754 A (0.57 A of overlap, inside the ordinary allowance) and
#: the closest S-S is 3.338 A. The only sulfur contacts that fall below their limits are the
#: deepest overlaps measured anywhere in the fixtures -- a 2.303 A C-S and a 2.239 A N-S,
#: both in the 6.60 A EM model -- and those are exactly what should be reported.
POLAR_ELEMENTS: Final[frozenset[str]] = frozenset({"N", "O"})

#: Allowed van der Waals overlap for an ordinary non-bonded contact, in Angstroms.
#:
#: MEASURED, from the two fixtures that contain no defects. Over all non-bonded,
#: non-neighbour contacts in the AlphaFold models dnmt3a and arf19, the deepest overlap
#: involving at least one non-polar atom is 0.448 A (dnmt3a) and 0.252 A (arf19). 0.60
#: clears the larger of those by 0.15 A, which is the margin for structures outside the
#: fixture set. The resulting limits are C-C 2.80, C-N 2.65, C-O 2.62, C-S 2.90,
#: S-S 3.00 A.
#:
#: It is deliberately well above what a crystallographer would use. MolProbity's clashscore
#: calls a contact bad at 0.40 A of overlap; applied here that reports 1,279 contacts across
#: the four deposited and predicted fixtures, 21 of them in dnmt3a and 16 in arf19, which
#: are ordinary tight packing in an AlphaFold model rather than errors. DODO's job is to
#: catch geometry DODO broke, and measured on fresh ``rebuild()`` output those defects are
#: 0.1-2.5 A contacts, not 2.7 A ones. Being strict here would cost far more in false
#: positives than it buys in sensitivity.
ALLOWED_OVERLAP: Final[float] = 0.60

#: Allowed van der Waals overlap when BOTH atoms are in :data:`POLAR_ELEMENTS`, in
#: Angstroms.
#:
#: MEASURED. A hydrogen bond puts two heavy atoms 2.6-3.2 A apart, and every alpha helix and
#: beta sheet in the input is held together by them: across the four deposited fixtures
#: there are 12,063 non-bonded N/O-to-N/O pairs between 2.6 and 3.2 A (659 in dnmt3a, 476 in
#: arf19, 1,194 in p300, 9,031 in 6kn7). Under a single 3.2 A cutoff every one of them is a
#: false finding, which is the mistake this module exists to avoid.
#:
#: The element-aware limits above already clear the bulk of them -- N-O at 3.07 - 0.60 =
#: 2.47 A sits below the normal hydrogen-bonding range -- so what this constant buys is the
#: short tail. The deepest polar overlap measured is 0.832 A (an N-O pair at 2.238 A in
#: 6kn7) and the deepest in a high-quality model is 0.807 A (ASN611 ND2 to HIS613 NE2 at
#: 2.293 A in dnmt3a, radius sum 3.10 -- a short but perfectly real hydrogen bond). 0.90
#: clears both, giving limits N-N 2.20, N-O 2.17, O-O 2.14 A.
#:
#: Setting this equal to :data:`ALLOWED_OVERLAP` -- that is, treating polar pairs like any
#: other -- adds 99 findings across the four fixtures (1 in dnmt3a, 0 in arf19, 1 in p300,
#: 98 in 6kn7), every one of them a real hydrogen bond.
HBOND_ALLOWED_OVERLAP: Final[float] = 0.90

#: Longest SG-SG separation treated as a disulfide bond rather than a clash, in Angstroms.
#:
#: MEASURED: the fixtures contain 3 disulfides, at 2.029, 2.034 and 2.044 A, and the
#: next-closest SG-SG pair anywhere in them is 3.338 A (two cysteines in a metal site).
#: 2.50 A sits in that gap with room for a strained bridge, and no pair of free thiols can
#: sit that close, so nothing is masked by choosing the upper end. Without this exemption
#: each disulfide is the deepest "clash" in its structure, at 1.0 A inside the S-S limit.
DISULFIDE_MAX_DISTANCE: Final[float] = 2.50

#: Distance below which two heavy atoms of the same residue are taken to be bonded when
#: the residue is not in :data:`~dodo.validate.reference.RESIDUE_BONDS`, in Angstroms.
#: Reuses the measured cutoff from that module, which separates covalent bonds (1.00-1.85)
#: from 1-3 contacts (2.10 and up) with only 4 exceptions in 197,906 measured pairs.
HEAVY_BOND_CUTOFF: Final[float] = BOND_CUTOFF

#: Same, for pairs where either atom is sulfur, selenium or phosphorus, in Angstroms.
#: Those bonds are genuinely longer than :data:`HEAVY_BOND_CUTOFF` allows -- C-SE in
#: selenomethionine is 1.95 A and S-S is 2.03 A -- so a single light-atom cutoff would
#: leave the selenium of an MSE residue unbonded and then report it as clashing with the
#: carbon it is bonded to.
LARGE_ATOM_BOND_CUTOFF: Final[float] = 2.10

#: Elements skipped entirely, because DODO never places them and heavy-atom contact
#: analysis is the standard measure. Keeping them would require a hydrogen bonding model:
#: an explicit-H input names its hydrogens H, HA, HB2 and so on, none of which appear in
#: the measured bond tables, so every hydrogen would be an unbonded atom 1.0 A from its
#: parent and would be reported as a clash.
SKIPPED_ELEMENTS: Final[frozenset[str]] = frozenset({"H", "D"})

#: Number of bonds within which a pair is exempt from contact checking.
#:
#: 3, i.e. 1-2 (bonded), 1-3 and 1-4 pairs are all excluded. Measured on the four deposited
#: fixtures, 1-2 pairs run 1.010-3.246 A, 1-3 pairs start at 2.096 A and 1-4 pairs start at
#: 2.404 A. All three ranges reach below the ordinary limit of 2.80 A, so all three have to
#: go, and the counts say by how much: without these exclusions the four fixtures report
#: 97,457 bonded pairs, 115,389 1-3 pairs and 2,016 1-4 pairs as clashes.
#:
#: They are fixed by bond lengths, bond angles and one rotatable dihedral respectively. A
#: 1-4 pair reaching 2.40 A simply means that dihedral is near cis, which is legitimate
#: geometry and not a collision.
#:
#: The cost of excluding 1-4 pairs is real but small: it means this module cannot see a
#: defect confined to a single dihedral. That is bond-and-angle validation's job, not
#: clash detection's, and DODO does not alter intra-residue geometry -- folded domains move
#: as rigid bodies.
EXCLUDE_WITHIN_BONDS: Final[int] = 3

#: How many clashing pairs :func:`validate_clashes` describes in detail by default.
#:
#: The COUNT (:attr:`ClashReport.n_violations`) is always exact; this bounds only the list. Each
#: described pair is a Python object with a formatted sentence, about 1 KB, and atoms piled on one
#: point clash with each other pairwise: 800 coincident atoms are 311,395 findings, which took
#: 295 MB and 1.2 s to describe, and the number grows with the square of the pile. The same
#: reasoning, and the same value, as :data:`dodo.validate.impossible.DEFAULT_MAX_PAIRS`: far
#: above any structure that is merely defective (the worst fixture, v1's own broken output, has
#: 1,302), and a bound on one that is degenerate.
DEFAULT_MAX_VIOLATIONS: Final[int] = 10_000

#: Kinds of violation :func:`validate_clashes` can report.
ClashKind = Literal["atom_contact", "ca_contact", "non_finite"]

#: Whose geometry a clash is, when the structure can say.
#:
#: * ``"rebuilt"`` -- at least one of the two residues was generated by DODO.
#: * ``"input"`` -- both residues are input geometry **in the same region**. DODO moves a region
#:   as one rigid body or not at all, so the two atoms are exactly as far apart as the input
#:   had them: the contact was inherited, not made.
#: * ``"unknown"`` -- everything else. That is a structure with no region annotation (one read
#:   back from a file), and also a contact between two *different* regions neither of which was
#:   generated. The second case is deliberately not called ``"input"``: folded domains are
#:   repositioned relative to each other, so two of them in contact may be DODO's placement and
#:   not the input's.
ClashProvenance = Literal["rebuilt", "input", "unknown"]


def contact_limit(
    element_a: str,
    element_b: str,
    *,
    allowed_overlap: float = ALLOWED_OVERLAP,
    hbond_allowed_overlap: float = HBOND_ALLOWED_OVERLAP,
) -> float:
    """Minimum acceptable separation for a non-bonded contact between two elements.

    ``r(a) + r(b) - overlap``, where the radii are Bondi's (:data:`VDW_RADII`) and the
    overlap is :data:`HBOND_ALLOWED_OVERLAP` when both elements are in
    :data:`POLAR_ELEMENTS` and :data:`ALLOWED_OVERLAP` otherwise.

    Parameters
    ----------
    element_a, element_b
        Element symbols. Case-insensitive; an unrecognized element gets
        :data:`DEFAULT_VDW_RADIUS`.
    allowed_overlap, hbond_allowed_overlap
        Overrides for the two measured overlap allowances, in Angstroms.

    Returns
    -------
    float
        The limit in Angstroms. Contacts strictly below it are clashes.

    Examples
    --------
    >>> round(contact_limit("C", "C"), 3)
    2.8
    >>> round(contact_limit("N", "O"), 3)
    2.17
    """
    a = element_a.upper()
    b = element_b.upper()
    radius_sum = VDW_RADII.get(a, DEFAULT_VDW_RADIUS) + VDW_RADII.get(b, DEFAULT_VDW_RADIUS)
    overlap = (
        hbond_allowed_overlap if a in POLAR_ELEMENTS and b in POLAR_ELEMENTS else allowed_overlap
    )
    return float(radius_sum - overlap)


def ca_only_residue_mask(structure: Structure) -> np.ndarray:
    """Which residues are represented by an alpha carbon and nothing else.

    These are DODO's rebuilt regions. The distinction is drawn from the atoms actually
    present rather than from the region assignment, so it holds for a structure read back
    from a file with no domain annotation -- which is how a user validates DODO output.

    Parameters
    ----------
    structure
        The structure to inspect.

    Returns
    -------
    np.ndarray
        Boolean mask over residues, ``(n_residues,)``. ``True`` where the residue has
        exactly one atom and that atom is named ``CA``.

    Notes
    -----
    A residue with N, CA, C and O but no side chain (what ``rebuild(backbone=True)``
    produces) is *not* CA-only: it has real backbone atoms, so element-aware contact
    limits apply to it and are more informative than a single CA exclusion sphere.
    """
    counts = np.diff(structure.residue_atom_offsets)
    single = counts == 1
    mask = np.zeros(structure.n_residues, dtype=bool)
    if not single.any():
        return mask
    first_atom = structure.residue_atom_offsets[:-1][single]
    mask[single] = structure.atom_name[first_atom] == "CA"
    return mask


def _build_bond_tables() -> tuple[
    np.ndarray, np.ndarray, tuple[tuple[np.ndarray, np.ndarray], ...]
]:
    """Lay :data:`~dodo.validate.reference.RESIDUE_BONDS` out for array lookups.

    Returns the sorted atom names the tables mention, the sorted residue types, and for each
    type its bonds as two arrays of positions in the atom-name list.
    """
    names = np.array(
        sorted({atom for table in RESIDUE_BONDS.values() for bond in table for atom in bond})
    )
    column = {str(name): index for index, name in enumerate(names)}
    types = np.array(sorted(RESIDUE_BONDS))
    columns = tuple(
        (
            np.array([column[a] for a, _ in RESIDUE_BONDS[str(kind)]], dtype=np.int64),
            np.array([column[b] for _, b in RESIDUE_BONDS[str(kind)]], dtype=np.int64),
        )
        for kind in types
    )
    return names, types, columns


_BOND_ATOM_NAMES, _BOND_RESIDUE_TYPES, _BOND_COLUMNS = _build_bond_tables()


def _encode(values: np.ndarray, vocabulary: np.ndarray) -> np.ndarray:
    """Position of each value in a sorted vocabulary, or -1 where it is not in it."""
    position = np.clip(np.searchsorted(vocabulary, values), 0, vocabulary.size - 1)
    encoded: np.ndarray = np.where(vocabulary[position] == values, position, -1).astype(np.int64)
    return encoded


def _intra_residue_bonds(structure: Structure) -> np.ndarray:
    """Covalent bonds inside residues, from the measured tables with a distance fallback.

    Returns ``(n, 2)`` atom pairs, lower index first, in no particular order and possibly
    repeated; :func:`covalent_bond_pairs` sorts and deduplicates.

    The table bonds are looked up for all residues of a type at once. This was a Python loop
    over residues -- 31 ms of the clash check on the 7,781 residues of 6kn7, against 3 ms for
    the same 54,798 bonds. Only residues with an atom the tables do not account for are still
    visited one at a time.
    """
    residue_of = structure.residue_index.astype(np.int64)
    width = _BOND_ATOM_NAMES.size
    # The first atom of each name in each residue. First occurrence wins: a duplicated atom
    # name inside one residue means the reader kept two alternate conformers, and bonding both
    # copies would invent a bond between them; the duplicate is left unbonded and picked up by
    # the fallback below, which bonds it to its real neighbours.
    codes = _encode(structure.atom_name, _BOND_ATOM_NAMES)
    named = np.flatnonzero(codes >= 0)
    keys, first = np.unique(residue_of[named] * width + codes[named], return_index=True)
    flat = np.full(structure.n_residues * width, -1, dtype=np.int64)
    flat[keys] = named[first]
    slot = flat.reshape(structure.n_residues, width)

    bonded = np.zeros(structure.n_atoms, dtype=bool)
    found: list[np.ndarray] = []
    kinds = _encode(structure.residue_name, _BOND_RESIDUE_TYPES)
    for kind in np.unique(kinds[kinds >= 0]).tolist():
        rows = np.flatnonzero(kinds == kind)
        column_a, column_b = _BOND_COLUMNS[kind]
        atom_a = slot[rows[:, None], column_a[None, :]].ravel()
        atom_b = slot[rows[:, None], column_b[None, :]].ravel()
        present = (atom_a >= 0) & (atom_b >= 0)
        atom_a, atom_b = atom_a[present], atom_b[present]
        bonded[atom_a] = True
        bonded[atom_b] = True
        found.append(np.stack([np.minimum(atom_a, atom_b), np.maximum(atom_a, atom_b)], axis=1))

    # Atoms the tables said nothing about: the selenium of a selenomethionine deposited as
    # MET, the phosphate of a phosphoserine deposited as SER, or every atom of a residue with
    # no table at all. Bond them by distance. Without this, each one is an unbonded atom
    # sitting 1.2-1.9 A from its own parent and is reported as clashing with it. The terminal
    # OXT used to be the common case here -- 32 of them across the fixtures, one per chain --
    # and is now covered by the reference table directly; the fallback stays because modified
    # residues are not, and cannot all be enumerated.
    offsets = structure.residue_atom_offsets
    in_a_residue_of_several = np.diff(offsets)[residue_of] >= 2
    extra: list[tuple[int, int]] = []
    for residue in np.unique(residue_of[~bonded & in_a_residue_of_several]).tolist():
        start = int(offsets[residue])
        stop = int(offsets[residue + 1])
        unbonded = np.flatnonzero(~bonded[start:stop]) + start
        coords = structure.xyz[start:stop]
        distances = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
        large = np.array(
            [str(e).upper() in {"S", "SE", "P"} for e in structure.element[start:stop]],
            dtype=bool,
        )
        cutoff = np.where(
            large[:, None] | large[None, :], LARGE_ATOM_BOND_CUTOFF, HEAVY_BOND_CUTOFF
        )
        candidate = (distances < cutoff) & (distances > 0.0)
        for orphan in unbonded:
            for other in np.flatnonzero(candidate[orphan - start]) + start:
                extra.append((int(min(orphan, other)), int(max(orphan, other))))
    found.append(np.asarray(extra, dtype=np.int64).reshape(-1, 2))
    return np.concatenate(found)


def _first_atom_named(structure: Structure, name: str) -> np.ndarray:
    """Atom index of each residue's first atom called ``name``, or -1 where it has none."""
    hits = np.flatnonzero(structure.atom_name == name)
    first = np.full(structure.n_residues, structure.n_atoms, dtype=np.int64)
    # minimum, not assignment: a residue that kept two alternate conformers has the name
    # twice, and the first is the one the rest of this module bonds.
    np.minimum.at(first, structure.residue_index[hits], hits)
    first[first == structure.n_atoms] = -1
    return first


def _peptide_junctions(
    structure: Structure,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Every C(i), N(i+1) pair within a chain, bonded or not.

    Returns the first residue of each pair, the two atom indices, and their separation. The
    separation is handed back rather than applied so that the gate is the caller's decision.

    One vectorized pass. This was a Python loop over residues that searched each residue's
    atom names twice -- 22 ms of a 182 ms clash check on the 61,511-atom 6kn7, against 0.4 ms
    for the same pairs.
    """
    if structure.n_residues < 2:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, empty, np.zeros(0, dtype=np.float64)
    carbon = _first_atom_named(structure, "C")[:-1]
    nitrogen = _first_atom_named(structure, "N")[1:]
    # Only within a chain: two residues adjacent in index but on different chains are not
    # bonded, and a real collision between two chain termini must stay visible.
    first = np.flatnonzero(
        (structure.chain_index[:-1] == structure.chain_index[1:]) & (carbon >= 0) & (nitrogen >= 0)
    )
    carbon, nitrogen = carbon[first], nitrogen[first]
    length = np.linalg.norm(structure.xyz[carbon] - structure.xyz[nitrogen], axis=1)
    return first, carbon, nitrogen, length


def _inter_residue_bonds(
    structure: Structure,
    peptides: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """Peptide C(i)-N(i+1) bonds and disulfide SG-SG bridges, as ``(n, 2)`` atom pairs.

    ``peptides`` is :func:`_peptide_junctions` for this structure, for a caller that already
    has it.
    """
    _, carbon, nitrogen, length = _peptide_junctions(structure) if peptides is None else peptides
    # Distance-gated so that a chain break -- residues adjacent in index because the
    # unmodelled ones in between are simply absent -- does not get a phantom bond spanning
    # tens of Angstroms, which would then exempt everything within 3 bonds of it at the far
    # end of the gap.
    bonded = length <= BOND_CUTOFF
    carbon, nitrogen = carbon[bonded], nitrogen[bonded]
    bonds = np.stack([np.minimum(carbon, nitrogen), np.maximum(carbon, nitrogen)], axis=1)

    # Disulfides. A CYS SG-SG pair at ~2.05 A is a bond; there are 20 in the fixtures and
    # every one would otherwise be the worst "clash" in its structure.
    sulfurs = np.flatnonzero(structure.atom_name == "SG")
    if sulfurs.size > 1:
        tree = cKDTree(structure.xyz[sulfurs])
        local = tree.query_pairs(DISULFIDE_MAX_DISTANCE, output_type="ndarray")
        if local.shape[0]:
            atom_a = sulfurs[local[:, 0]]
            atom_b = sulfurs[local[:, 1]]
            bridges = np.stack([np.minimum(atom_a, atom_b), np.maximum(atom_a, atom_b)], axis=1)
            bonds = np.concatenate([bonds, bridges])
    return bonds


def covalent_bond_pairs(structure: Structure) -> np.ndarray:
    """Every covalent bond in a structure, as atom index pairs.

    Three sources, in order of authority: the measured intra-residue tables in
    :mod:`dodo.validate.reference`, a distance fallback for atoms and residues those
    tables do not cover, and the two inter-residue bonds that exist in a protein --
    peptide C(i)-N(i+1) and disulfide SG-SG.

    Parameters
    ----------
    structure
        The structure to bond.

    Returns
    -------
    np.ndarray
        ``(n_bonds, 2)`` int64 array of atom index pairs, each with the lower index first,
        sorted and deduplicated. Empty with shape ``(0, 2)`` for a CA-only structure,
        which has no covalent bonds at all -- a CA-CA virtual bond is not one.

    Examples
    --------
    >>> from dodo.io import read_structure
    >>> bonds = covalent_bond_pairs(read_structure("x.pdb"))   # doctest: +SKIP
    """
    return _covalent_bonds(structure, None)


def _covalent_bonds(
    structure: Structure,
    peptides: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None,
) -> np.ndarray:
    """:func:`covalent_bond_pairs`, for a caller that already has :func:`_peptide_junctions`."""
    array = np.concatenate(
        [_intra_residue_bonds(structure), _inter_residue_bonds(structure, peptides)]
    )
    if array.shape[0] == 0:
        return np.zeros((0, 2), dtype=np.int64)
    # Sorted and deduplicated through one integer per bond. The rows are the ones
    # np.unique(axis=0) returns, in the same order -- the lower index is first in every row
    # and the higher is below n_atoms -- in a third of the time: 14.2 -> 4.9 ms on the
    # 62,548 bonds of 6kn7.
    n_atoms = structure.n_atoms
    keys = np.unique(array[:, 0] * n_atoms + array[:, 1])
    return np.stack([keys // n_atoms, keys % n_atoms], axis=1)


def _chain_bonds(structure: Structure) -> np.ndarray:
    """Return the bonds the three-bond exclusion is counted along.

    Every covalent bond (:func:`covalent_bond_pairs`), plus the peptide bond of each junction
    that is **strained rather than absent**: residues numbered consecutively in one chain whose
    C and N are past the bonding cutoff but no further apart than
    :data:`~dodo.validate.bonds.SEAM_MAX_LENGTH`, the longest junction the bond validator
    still calls a seam and the writer still draws.

    Leaving those out would report ordinary backbone geometry as collisions. Where a rebuilt
    region meets a folded domain the two alpha carbons are one virtual bond apart whether or
    not the C-N bond between them closed, so CA(i) and N(i+1) sit about 2.4 A apart either
    way. With the bond in the graph that is a 1-3 pair. Without it -- because C-N came out at
    1.95 A instead of 1.90 -- it is a "non-bonded" carbon and nitrogen inside their 2.65 A
    limit, and a distance that did not change becomes a clash. The junction *is* a finding,
    and :func:`~dodo.validate.bonds.validate_bonds` makes it, once, as a seam or a chain
    break; this module's job there is the pairs beyond three bonds, which it still checks.

    Not returned by :func:`covalent_bond_pairs`, which lists bonds that exist.
    """
    peptides = _peptide_junctions(structure)
    bonds = _covalent_bonds(structure, peptides)
    first, carbon, nitrogen, length = peptides
    apart = np.flatnonzero(length > BOND_CUTOFF)
    if apart.size:
        # Imported here because dodo.validate.bonds imports this module (through conect).
        from .bonds import SEAM_MAX_LENGTH

        strained = apart[length[apart] <= SEAM_MAX_LENGTH]
        if strained.size:
            strained = strained[contiguous_junctions(structure)[first[strained]]]
        if strained.size:
            low = np.minimum(carbon[strained], nitrogen[strained])
            high = np.maximum(carbon[strained], nitrogen[strained])
            bonds = np.concatenate([bonds, np.stack([low, high], axis=1)])
    return bonds


def _bonded_junctions(structure: Structure) -> np.ndarray:
    """Say, for each residue ``i`` but the last, whether residue ``i + 1`` is joined to it.

    This is the question the positional exemption has to ask, and the residue index cannot
    answer it: two residues are adjacent in index across a chain end, and across a stretch of
    residues that was never modelled, and in neither case are they neighbours in the polymer.

    A junction is joined when the two residues are in one chain and either

    * they are numbered consecutively -- :func:`~dodo.validate._common.contiguous_junctions`,
      the rule the bond validator uses to decide where a bond is expected; or
    * their numbers skip, but their alpha carbons are one *trans* virtual bond apart: between
      :data:`~dodo.constants.CA_CA_BOND_LENGTH` less
      :data:`~dodo.validate.bonds.DEFAULT_CA_CA_TOLERANCE` and
      :data:`~dodo.validate.reference.CA_CA_TRANS_LENGTH` plus it, 3.61-4.03 A. Numbering
      that skips without a break is common (antibody and protease numbering schemes do it),
      and the bond validator's own tolerance is what says the two are bonded.

    The lower bound is the point of the second rule. The bond validator also accepts a *cis*
    virtual bond, down to 2.99 A, but only between residues the numbering already says are
    consecutive. Across a numbering gap there is nothing but the distance to go on, and at
    3.0 A a cis bond and a collision look the same -- the alpha-carbon limit is 3.2 A. Reading
    that as a bond would let a clash vouch for itself, so it is not: a pair that close across
    a gap is reported.
    """
    joined = contiguous_junctions(structure)
    gaps = np.flatnonzero((structure.chain_index[:-1] == structure.chain_index[1:]) & ~joined)
    if gaps.size:
        # Imported here because dodo.validate.bonds imports this module (through conect).
        from .bonds import DEFAULT_CA_CA_TOLERANCE

        alpha = _first_atom_named(structure, "CA")
        first, second = alpha[gaps], alpha[gaps + 1]
        measurable = (first >= 0) & (second >= 0)
        distance = np.full(gaps.size, np.inf)
        distance[measurable] = np.linalg.norm(
            structure.xyz[first[measurable]] - structure.xyz[second[measurable]], axis=1
        )
        joined[gaps] = (distance >= CA_CA_BOND_LENGTH - DEFAULT_CA_CA_TOLERANCE) & (
            distance <= CA_CA_TRANS_LENGTH + DEFAULT_CA_CA_TOLERANCE
        )
    return joined


def _junction_breaks(structure: Structure) -> np.ndarray:
    """Per residue, how many junctions before it are NOT joined (see :func:`_bonded_junctions`).

    Two residues with the same count have nothing but joined junctions between them, which
    turns "are these two connected through the chain?" into one comparison per pair.
    """
    breaks = np.zeros(structure.n_residues, dtype=np.int64)
    if structure.n_residues > 1:
        np.cumsum(~_bonded_junctions(structure), out=breaks[1:])
    return breaks


def _pair_keys(atom_a: np.ndarray, atom_b: np.ndarray, n_atoms: int) -> np.ndarray:
    """Encode unordered atom index pairs as sortable int64 keys."""
    low = np.minimum(atom_a, atom_b).astype(np.int64)
    high = np.maximum(atom_a, atom_b).astype(np.int64)
    keys: np.ndarray = low * n_atoms + high
    return keys


def _neighbour_table(bonds: np.ndarray, n_atoms: int) -> tuple[np.ndarray, np.ndarray]:
    """Build a padded adjacency table ``(n_atoms, max_degree)`` and a per-atom degree.

    Row ``a`` lists the atoms bonded to ``a`` in the order the bonds list them, padded with -1.
    Built with one stable sort rather than a Python loop over the bonds, which was 35 ms of a
    182 ms clash check on 6kn7's 62,548 bonds against 1.3 ms for the identical table.
    """
    degree = np.bincount(bonds.ravel(), minlength=n_atoms).astype(np.int64)
    max_degree = int(degree.max()) if n_atoms else 0
    table = np.full((n_atoms, max(max_degree, 1)), -1, dtype=np.int64)
    # Each bond (a, b) contributes a -> b and then b -> a, in bond order. Laid out flat that is
    # a0, b0, a1, b1, ... as sources against b0, a0, b1, a1, ... as targets. A stable sort by
    # source keeps each atom's partners in that order, and an entry's column is its rank
    # within its source's run.
    source = bonds.ravel()
    target = bonds[:, ::-1].ravel()
    order = np.argsort(source, kind="stable")
    grouped = source[order]
    first_of_run = np.concatenate([[0], np.cumsum(degree)[:-1]])
    table[grouped, np.arange(source.size) - first_of_run[grouped]] = target[order]
    return table, degree


def _bonded_within_keys(bonds: np.ndarray, n_atoms: int) -> np.ndarray:
    """Sorted keys of every pair separated by at most three bonds.

    Built from the adjacency table directly rather than by multiplying a sparse matrix
    three times: the graph has maximum degree 4, so the three relations are cheap to write
    out. 1-2 pairs are the bonds; 1-3 pairs are two distinct neighbours of a common atom;
    1-4 pairs are a neighbour of one bond end crossed with a neighbour of the other.

    "Three" is :data:`EXCLUDE_WITHIN_BONDS`, which is where the justification lives. It is
    written out rather than looped over because each of the three relations has its own
    closed form; a general breadth-first version would be slower and no clearer, and the
    depth is not something a caller should be tuning.
    """
    if bonds.shape[0] == 0:
        return np.zeros(0, dtype=np.int64)
    assert EXCLUDE_WITHIN_BONDS == 3, "the three relations below are written out by hand"
    table, _ = _neighbour_table(bonds, n_atoms)
    width = table.shape[1]

    keys = [_pair_keys(bonds[:, 0], bonds[:, 1], n_atoms)]

    # 1-3: every pair of distinct neighbours of the same atom.
    for i in range(width):
        for j in range(i + 1, width):
            left = table[:, i]
            right = table[:, j]
            valid = (left >= 0) & (right >= 0)
            if valid.any():
                keys.append(_pair_keys(left[valid], right[valid], n_atoms))

    # 1-4: neighbours of one bond end against neighbours of the other, skipping the two
    # ends themselves (those pairs are 1-2 or 1-3 and are already covered).
    ends_a = bonds[:, 0]
    ends_b = bonds[:, 1]
    for i in range(width):
        left = table[ends_a, i]
        for j in range(width):
            right = table[ends_b, j]
            valid = (
                (left >= 0) & (right >= 0) & (left != right) & (left != ends_b) & (right != ends_a)
            )
            if valid.any():
                keys.append(_pair_keys(left[valid], right[valid], n_atoms))

    merged = np.unique(np.concatenate(keys))
    return merged


@dataclass(frozen=True, slots=True)
class ClashViolation:
    """One pair of atoms placed closer together than physics allows.

    Attributes
    ----------
    kind
        ``"atom_contact"`` for a contact judged against element-aware van der Waals
        limits, ``"ca_contact"`` for one involving the alpha carbon of a CA-only residue
        and judged against :data:`dodo.constants.CA_CLASH_DISTANCE`, and ``"non_finite"``
        for an atom whose coordinate is NaN or infinite -- which cannot be tested for
        clashes at all, so it is reported rather than silently dropped.
    atom_a, atom_b
        Atom indices, ``atom_a < atom_b``. ``atom_b`` is ``None`` for ``"non_finite"``,
        which concerns one atom.
    residue_a, residue_b
        Residue indices the atoms belong to, 0-based positional. ``residue_b`` is ``None``
        for ``"non_finite"``.
    label_a, label_b
        The residues as :meth:`dodo.structure.Structure.residue_label` renders them, e.g.
        ``"A:GLU142"``. ``label_b`` is ``None`` for ``"non_finite"``.
    atom_name_a, atom_name_b
        PDB atom names, e.g. ``"CA"``, ``"OD1"``.
    separation
        Measured distance in Angstroms; NaN for ``"non_finite"``.
    limit
        The minimum acceptable separation this pair was judged against, in Angstroms; NaN
        for ``"non_finite"``.
    message
        A complete, self-contained sentence naming both residues, the measured distance and
        the limit.
    provenance
        Whose geometry this is; see :data:`ClashProvenance`. ``"input"`` only when the contact
        is provably the input's own. Always ``"unknown"`` for a structure read from a file,
        which carries no record of what was rebuilt.
    chain_a, chain_b
        Positional chain index of each residue, as in
        :attr:`dodo.structure.Structure.chain_index`. Equal for a contact within one chain.
        ``chain_b`` is ``None`` for ``"non_finite"``.
    """

    kind: ClashKind
    atom_a: int
    atom_b: int | None
    residue_a: int
    residue_b: int | None
    label_a: str
    label_b: str | None
    atom_name_a: str
    atom_name_b: str | None
    separation: float
    limit: float
    message: str
    provenance: ClashProvenance = "unknown"
    chain_a: int = -1
    chain_b: int | None = None

    def __str__(self) -> str:
        return self.message

    @property
    def overlap(self) -> float:
        """How far inside the limit this contact sits, in Angstroms. NaN if unmeasurable."""
        return self.limit - self.separation


@dataclass(frozen=True, slots=True, eq=False)
class ClashReport:
    """The result of :func:`validate_clashes`: what was checked, and what failed.

    ``eq=False`` for the same reason :class:`dodo.geometry.metrics.TraceReport` uses it:
    a generated ``__eq__`` would compare numpy arrays with ``==`` and raise "truth value of
    an array is ambiguous" the first time two reports were compared or put in a set.

    Attributes
    ----------
    n_atoms
        Atoms in the structure.
    n_residues
        Residues in the structure.
    n_ca_only_residues
        How many residues are alpha-carbon only, i.e. how much of the structure is a
        rebuilt region. 0 for an unmodified all-atom input.
    n_pairs_checked
        Atom pairs whose separation was measured against a limit -- that is, pairs inside
        the search radius that survived every exclusion. Not the total number of pairs in
        the structure, which is quadratic and never enumerated.
    n_pairs_excluded
        Pairs inside the search radius that were excluded: within three bonds of each other
        (which covers disulfide bridges), or -- where a residue is a lone alpha carbon and has
        no bonds to count -- within ``ca_exclude_within`` joined residues. Reported because it
        is the number that shows whether the exclusions are doing anything.
    n_atoms_skipped
        Atoms left out of the geometry entirely: hydrogens and non-finite coordinates.
    violations
        The violations found, ordered by residue then atom index. All of them, unless there
        are more than the ``max_violations`` the check was run with, in which case these are
        the deepest overlaps and :attr:`n_violations` is the number there really are.
    n_violations
        How many violations were found. Exact whatever the cap, and what ``ok`` and the
        summary go by.
    atom_limits
        The ``(low, high)`` range of element-aware limits actually applied, in Angstroms,
        or ``None`` when no all-atom pair was checked.
    ca_clash_distance
        The limit applied to pairs involving a CA-only residue, in Angstroms.
    search_radius
        The KD-tree query radius used, in Angstroms: the largest limit in play, since no
        pair beyond it can violate anything.
    n_inherited
        How many of the violations are the input's own -- labelled ``"input"``, see
        :data:`ClashProvenance`. Exact whatever the cap, like :attr:`n_violations`. Always 0
        when :attr:`provenance_known` is False.
    provenance_known
        Whether the structure said which of its regions DODO generated. True for a structure
        straight from :func:`~dodo.rebuild`; False for one read from a file, where every
        violation is ``"unknown"`` and nothing can be concluded from none being ``"input"``.
    """

    n_atoms: int
    n_residues: int
    n_ca_only_residues: int
    n_pairs_checked: int
    n_pairs_excluded: int
    n_atoms_skipped: int
    violations: tuple[ClashViolation, ...]
    atom_limits: tuple[float, float] | None
    ca_clash_distance: float
    search_radius: float
    n_violations: int = -1
    n_inherited: int = -1
    provenance_known: bool = False

    def __post_init__(self) -> None:
        # A report built without a count (by hand, or by code older than the cap) has listed
        # everything it found.
        if self.n_violations < 0:
            object.__setattr__(self, "n_violations", len(self.violations))
        if self.n_inherited < 0:
            object.__setattr__(self, "n_inherited", len(self.of_provenance("input")))

    @property
    def ok(self) -> bool:
        """True when nothing was violated."""
        return self.n_violations == 0

    def __bool__(self) -> bool:
        return self.ok

    def __repr__(self) -> str:
        return (
            f"ClashReport({self.n_atoms} atoms, "
            f"{'no clashes' if self.ok else f'{self.n_violations} clashes'})"
        )

    def of_kind(self, kind: ClashKind) -> tuple[ClashViolation, ...]:
        """All violations of one kind, in report order."""
        return tuple(v for v in self.violations if v.kind == kind)

    def of_provenance(self, provenance: ClashProvenance) -> tuple[ClashViolation, ...]:
        """All violations with one provenance, in report order.

        ``report.of_provenance("rebuilt")`` is what DODO's own generation is answerable for;
        ``"input"`` is what it inherited. Of the violations *listed*: when the list was capped,
        :attr:`n_inherited` is the exact number of inherited ones.
        """
        return tuple(v for v in self.violations if v.provenance == provenance)

    @property
    def worst(self) -> ClashViolation | None:
        """The violation with the deepest overlap, or ``None`` if there are none.

        Deepest overlap rather than smallest separation, because the limits differ between
        pairs: a 2.30 A N-O contact (0.13 A inside its limit) is a much milder defect than
        a 2.30 A CA-CA contact (0.90 A inside its limit), and ranking by raw distance would
        put them the wrong way round.
        """
        measured = [v for v in self.violations if math.isfinite(v.overlap)]
        if not measured:
            return self.violations[0] if self.violations else None
        return max(measured, key=lambda v: v.overlap)

    @property
    def violating_residues(self) -> tuple[int, ...]:
        """Residue indices involved in at least one violation, ascending and unique."""
        found: set[int] = set()
        for violation in self.violations:
            found.add(violation.residue_a)
            if violation.residue_b is not None:
                found.add(violation.residue_b)
        return tuple(sorted(found))

    def summary(self) -> str:
        """One-line summary of what was checked and what was found."""
        parts = [
            f"{self.n_atoms} atoms",
            f"{self.n_residues} residues ({self.n_ca_only_residues} CA-only)",
            f"{self.n_pairs_checked} pairs checked, {self.n_pairs_excluded} excluded",
        ]
        if self.ok:
            parts.append("no clashes")
        else:
            inherited = (
                f" ({self.n_inherited} inherited from the input)" if self.n_inherited else ""
            )
            parts.append(f"{self.n_violations} clashes{inherited}")
            worst = self.worst
            if worst is not None and math.isfinite(worst.overlap):
                parts.append(f"worst {worst.separation:.3f} A vs {worst.limit:.2f} A limit")
        return ", ".join(parts)

    def describe(self, max_violations: int | None = 10) -> str:
        """Full multi-line description: the summary, then the violations one per line.

        Parameters
        ----------
        max_violations
            Truncate the list after this many, with a count of the remainder. Two
            interpenetrating domains produce thousands of pairs and an unreadable message;
            the worst few identify the failure. Violations are listed worst-overlap first
            for exactly that reason. ``None`` lists them all; a negative number is rejected.
        """
        limit = checked_limit("max_violations", max_violations)
        lines = [self.summary()]
        ordered = sorted(
            self.violations,
            key=lambda v: -v.overlap if math.isfinite(v.overlap) else -math.inf,
        )
        shown, _ = limited(ordered, limit)
        for violation in shown:
            lines.append(f"  - {violation.message}")
        # Against the exact count: the list itself may have been capped when it was built.
        remaining = self.n_violations - len(shown)
        if remaining > 0:
            lines.append(f"  - ... and {remaining} more clash(es)")
        return "\n".join(lines)

    def raise_if_invalid(self) -> None:
        """Raise :class:`~dodo.exceptions.GeometryError` if anything clashed.

        The one-liner for a caller that must not hand on a structure containing
        interpenetrating atoms.
        """
        if not self.ok:
            raise GeometryError(f"Steric clashes detected: {self.describe()}")


def _check_float(name: str, value: float) -> float:
    """Coerce to float and reject non-finite or negative values."""
    number = float(value)
    # A NaN limit makes every comparison below False, which disables the check silently
    # instead of failing loudly -- the exact failure mode this package exists to avoid.
    if not math.isfinite(number):
        raise GeometryError(f"{name} must be finite, got {number}.")
    if number < 0.0:
        raise GeometryError(f"{name} must be non-negative, got {number}.")
    return number


def validate_clashes(
    structure: Structure,
    *,
    allowed_overlap: float = ALLOWED_OVERLAP,
    hbond_allowed_overlap: float = HBOND_ALLOWED_OVERLAP,
    ca_clash_distance: float = CA_CLASH_DISTANCE,
    ca_exclude_within: int = CLASH_EXCLUDE_WITHIN_RESIDUES,
    atom_exclude_within: int = 0,
    max_violations: int | None = DEFAULT_MAX_VIOLATIONS,
) -> ClashReport:
    """Find atoms placed unphysically close together.

    Every close contact that a real structure legitimately contains is excluded first:
    covalent bonds, 1-3 and 1-4 pairs, disulfide bridges, and -- via a relaxed limit for
    N/O-to-N/O pairs -- hydrogen bonds. Nothing is excluded for being near in sequence, except
    around a residue that is a lone alpha carbon and so has no bonds to go by. See the module
    docstring for the measurements behind each.

    Parameters
    ----------
    structure
        The structure to check. Both all-atom and CA-only regions are handled; see the
        module docstring.
    allowed_overlap
        Van der Waals overlap tolerated in an ordinary contact, in Angstroms. Defaults to
        the measured :data:`ALLOWED_OVERLAP`. Lower it to be stricter -- 0.40 reproduces
        MolProbity's clash criterion, which on these fixtures reports ordinary tight
        packing as well as real defects.
    hbond_allowed_overlap
        Overlap tolerated when both atoms are in :data:`POLAR_ELEMENTS`, in Angstroms.
        Defaults to the measured :data:`HBOND_ALLOWED_OVERLAP`. Setting it equal to
        ``allowed_overlap`` turns the hydrogen-bond allowance off, which is only useful for
        demonstrating how many findings it suppresses.
    ca_clash_distance
        Minimum separation for any pair involving a CA-only residue's alpha carbon, in
        Angstroms. Defaults to :data:`dodo.constants.CA_CLASH_DISTANCE`, the value DODO's
        builder enforces while placing those atoms.
    ca_exclude_within
        How many residues apart a pair may be and still be exempt from the CA rule. Defaults
        to :data:`dodo.constants.CLASH_EXCLUDE_WITHIN_RESIDUES`. This is what keeps the
        boundary between a CA-only region and a folded domain from being reported: a rebuilt
        CA(i) sits about 2.4 A from N(i+1) of the folded residue it connects to, which is
        correct backbone geometry and not a collision.

        Counted along residues that are joined to each other, and only those: every junction
        between the two has to be one where the residues are consecutive in the chain's
        numbering, or whose alpha carbons are a virtual bond apart (see
        :func:`_bonded_junctions`). Two residues either side of a chain end or of an
        unmodelled stretch are adjacent in index and are *not* exempt.
    atom_exclude_within
        The same, for pairs where both residues have their atoms. Defaults to 0: such pairs
        are judged by the bond graph alone, which already exempts everything within three
        bonds -- across a peptide bond that is C-N, the six 1-3 and 1-4 backbone pairs, and
        the ones through a beta carbon or a proline ring.

        It was 1, which exempted every pair between adjacent residues, and that hid real
        contacts; see the module docstring. The argument is kept so that the old reading can
        still be asked for (``atom_exclude_within=1``), which is how a count taken under it is
        reproduced. It follows the rule above: joined residues only. What it costs on
        unmodified input is small and is all real: 12 more findings on the 6kn7 EM assembly,
        the closest an O-C pair at 2.524 A against a limit of 2.62, and none on the AlphaFold
        fixtures.
    max_violations
        The most clashing pairs to describe in detail; see :data:`DEFAULT_MAX_VIOLATIONS` for
        why there is a limit. It never changes what is counted --
        :attr:`ClashReport.n_violations` is exact -- only how many become findings, and the ones
        kept are the deepest overlaps. ``None`` describes every one.

    Returns
    -------
    ClashReport
        Everything measured and every violation. Truthy when there are no clashes.

    Raises
    ------
    EmptyStructureError
        If the structure has no atoms or no residues. There is nothing to report about.
    GeometryError
        If a threshold argument is negative or non-finite, or an ``exclude_within`` is
        negative. Bad *geometry* is reported rather than raised -- that is the point of the
        report -- but an unusable argument is a caller bug.

    Notes
    -----
    A junction whose peptide bond is strained -- C and N past the bonding cutoff, but no
    further apart than a seam may be -- still counts as a bond when pairs are measured in
    bonds, so the 1-3 and 1-4 pairs across it are not reported as collisions. The strain
    itself is :func:`~dodo.validate.bonds.validate_bonds`'s finding. See :func:`_chain_bonds`.

    Examples
    --------
    >>> import dodo
    >>> from dodo.validate.clashes import validate_clashes
    >>> report = validate_clashes(dodo.read_structure("model.pdb"))   # doctest: +SKIP
    >>> print(report.describe())                                     # doctest: +SKIP
    """
    if structure.n_atoms == 0:
        raise EmptyStructureError(f"Structure has no atoms (source: {structure.source!r}).")
    if structure.n_residues == 0:
        raise EmptyStructureError(f"Structure has no residues (source: {structure.source!r}).")
    allowed_overlap = _check_float("allowed_overlap", allowed_overlap)
    hbond_allowed_overlap = _check_float("hbond_allowed_overlap", hbond_allowed_overlap)
    ca_clash_distance = _check_float("ca_clash_distance", ca_clash_distance)
    if ca_exclude_within < 0:
        raise GeometryError(f"ca_exclude_within must be non-negative, got {ca_exclude_within}.")
    if atom_exclude_within < 0:
        raise GeometryError(f"atom_exclude_within must be non-negative, got {atom_exclude_within}.")
    limit = checked_limit("max_violations", max_violations)

    n_atoms = structure.n_atoms
    # Everything this needs to know about an atom's element is a property of the element, so
    # it is worked out once per distinct symbol and spread over the atoms: 11.5 -> 1.1 ms on
    # the 61,511 atoms of 6kn7, against upper-casing and looking up every atom's own string.
    kinds, kind_of = np.unique(structure.element, return_inverse=True)
    symbols = [str(kind)[:2].upper() for kind in kinds]
    violations: list[ClashViolation] = []

    # --- whose geometry is it ---------------------------------------------------------
    # Only a structure that knows its regions can say. One read from a file cannot, and every
    # finding on it stays "unknown" rather than being guessed at here.
    provenance_known = bool(structure.domains)
    codes = residue_provenance(structure) if provenance_known else None
    bodies = rigid_body_ids(structure) if provenance_known else None

    def provenance_of(first: int, second: int) -> ClashProvenance:
        if codes is None or bodies is None:
            return "unknown"
        if codes[first] == GENERATED_CODE or codes[second] == GENERATED_CODE:
            return "rebuilt"
        if codes[first] == INPUT_CODE == codes[second] and bodies[first] == bodies[second]:
            return "input"
        return "unknown"

    # --- decide which atoms take part -------------------------------------------------
    is_hydrogen = np.array([symbol in SKIPPED_ELEMENTS for symbol in symbols], dtype=bool)[kind_of]
    finite = np.all(np.isfinite(structure.xyz), axis=1)
    for atom in np.flatnonzero(~finite):
        residue = int(structure.residue_index[atom])
        label = structure.residue_label(residue)
        violations.append(
            ClashViolation(
                kind="non_finite",
                atom_a=int(atom),
                atom_b=None,
                residue_a=residue,
                residue_b=None,
                label_a=label,
                label_b=None,
                atom_name_a=str(structure.atom_name[atom]),
                atom_name_b=None,
                separation=float("nan"),
                limit=float("nan"),
                message=(
                    f"{label} atom {structure.atom_name[atom]} has a non-finite coordinate "
                    f"({structure.xyz[atom].tolist()}), so it cannot be checked for clashes; "
                    f"a NaN coordinate means an upstream sampler returned its failure "
                    f"instead of raising."
                ),
                provenance=provenance_of(residue, residue),
                chain_a=int(structure.chain_index[residue]),
            )
        )
    n_inherited = sum(1 for violation in violations if violation.provenance == "input")
    included = finite & ~is_hydrogen
    n_skipped = int((~included).sum())

    # --- limits, and therefore the search radius --------------------------------------
    radii = np.array(
        [VDW_RADII.get(symbol, DEFAULT_VDW_RADIUS) for symbol in symbols], dtype=np.float64
    )[kind_of]
    is_polar = np.array([symbol in POLAR_ELEMENTS for symbol in symbols], dtype=bool)[kind_of]
    ca_only = ca_only_residue_mask(structure)
    atom_is_ca_only = ca_only[structure.residue_index]

    present = radii[included] if included.any() else np.array([DEFAULT_VDW_RADIUS])
    largest_atom_limit = float(2.0 * present.max() - min(allowed_overlap, hbond_allowed_overlap))
    search_radius = max(largest_atom_limit, ca_clash_distance if ca_only.any() else 0.0)

    if not included.any() or search_radius <= 0.0:
        # Nothing measurable. Still a real report, not an exception: a structure of one
        # atom has no pairs and that is not an error.
        return ClashReport(
            n_atoms=n_atoms,
            n_residues=structure.n_residues,
            n_ca_only_residues=int(ca_only.sum()),
            n_pairs_checked=0,
            n_pairs_excluded=0,
            n_atoms_skipped=n_skipped,
            violations=tuple(violations),
            atom_limits=None,
            ca_clash_distance=ca_clash_distance,
            search_radius=float(search_radius),
            n_inherited=n_inherited,
            provenance_known=provenance_known,
        )

    # --- candidate pairs --------------------------------------------------------------
    atom_indices = np.flatnonzero(included)
    tree = cKDTree(structure.xyz[atom_indices])
    local_pairs = tree.query_pairs(search_radius, output_type="ndarray")
    if local_pairs.shape[0] == 0:
        pair_a = np.zeros(0, dtype=np.int64)
        pair_b = np.zeros(0, dtype=np.int64)
    else:
        pair_a = atom_indices[local_pairs[:, 0]]
        pair_b = atom_indices[local_pairs[:, 1]]
    low = np.minimum(pair_a, pair_b)
    high = np.maximum(pair_a, pair_b)
    pair_a, pair_b = low, high

    residue_a = structure.residue_index[pair_a]
    residue_b = structure.residue_index[pair_b]
    separation = np.linalg.norm(structure.xyz[pair_a] - structure.xyz[pair_b], axis=1)

    # --- classify: CA rule or all-atom rule -------------------------------------------
    ca_pair = atom_is_ca_only[pair_a] | atom_is_ca_only[pair_b]
    limits = np.where(
        is_polar[pair_a] & is_polar[pair_b],
        radii[pair_a] + radii[pair_b] - hbond_allowed_overlap,
        radii[pair_a] + radii[pair_b] - allowed_overlap,
    )
    limits = np.where(ca_pair, ca_clash_distance, limits)

    # --- exclusions -------------------------------------------------------------------
    # The bond graph decides: two atoms within three bonds of each other are held where they
    # are by bond lengths, angles and one dihedral, and are not a contact.
    bonded_keys = _bonded_within_keys(_chain_bonds(structure), n_atoms)
    excluded = np.zeros(pair_a.size, dtype=bool)
    if bonded_keys.size and pair_a.size:
        keys = _pair_keys(pair_a, pair_b, n_atoms)
        position = np.clip(np.searchsorted(bonded_keys, keys), 0, bonded_keys.size - 1)
        excluded = bonded_keys[position] == keys

    # Sequence position is consulted only where there is no bond graph to consult -- a pair
    # involving a lone alpha carbon -- or where the caller asked for it. And then it means
    # residues that are joined, not residues that are adjacent in index: the first test is
    # the cheap one and is all an ordinary all-atom structure ever pays.
    if pair_a.size and ((ca_exclude_within and ca_only.any()) or atom_exclude_within):
        exclude_gap = np.where(ca_pair, ca_exclude_within, atom_exclude_within)
        sequence_gap = np.abs(residue_a - residue_b)
        near = np.flatnonzero((sequence_gap > 0) & (sequence_gap <= exclude_gap))
        if near.size:
            breaks = _junction_breaks(structure)
            joined = breaks[residue_a[near]] == breaks[residue_b[near]]
            excluded[near[joined]] = True

    checked = ~excluded
    clashing = np.flatnonzero(checked & (separation < limits))
    n_violations = len(violations) + int(clashing.size)
    if codes is not None and bodies is not None and clashing.size:
        # Counted over every clashing pair, before the cap, so that it stays exact.
        first, second = residue_a[clashing], residue_b[clashing]
        n_inherited += int(
            np.count_nonzero(
                (codes[first] == INPUT_CODE)
                & (codes[second] == INPUT_CODE)
                & (bodies[first] == bodies[second])
            )
        )
    if limit is not None and clashing.size > limit:
        # More than will be described: keep the deepest overlaps, which are the ones that
        # identify the failure. Stable, so equal overlaps keep their atom order.
        depth = (limits - separation)[clashing]
        clashing = np.sort(clashing[np.argsort(-depth, kind="stable")[:limit]])

    # --- report -----------------------------------------------------------------------
    for raw_index in clashing:
        index = int(raw_index)
        label_a = structure.residue_label(int(residue_a[index]))
        label_b = structure.residue_label(int(residue_b[index]))
        name_a = str(structure.atom_name[pair_a[index]])
        name_b = str(structure.atom_name[pair_b[index]])
        if ca_pair[index]:
            which = (
                f"{label_a} is"
                if atom_is_ca_only[pair_a[index]] and not atom_is_ca_only[pair_b[index]]
                else f"{label_b} is"
                if atom_is_ca_only[pair_b[index]] and not atom_is_ca_only[pair_a[index]]
                else f"{label_a} and {label_b} are"
            )
            message = (
                f"{label_a} {name_a} and {label_b} {name_b} are "
                f"{separation[index]:.3f} A apart, closer than the minimum CA-CA approach "
                f"of {limits[index]:.2f} A; {which} alpha-carbon only, so one atom stands "
                f"for the whole residue's excluded volume."
            )
            kind: ClashKind = "ca_contact"
        else:
            element_a = symbols[kind_of[pair_a[index]]]
            element_b = symbols[kind_of[pair_b[index]]]
            message = (
                f"{label_a} {name_a} and {label_b} {name_b} are "
                f"{separation[index]:.3f} A apart, closer than the {limits[index]:.2f} A "
                f"minimum for a non-bonded {element_a}-{element_b} contact (van der Waals "
                f"radii {radii[pair_a[index]]:.2f} + {radii[pair_b[index]]:.2f} A less the "
                f"allowed overlap)."
            )
            kind = "atom_contact"
        violations.append(
            ClashViolation(
                kind=kind,
                atom_a=int(pair_a[index]),
                atom_b=int(pair_b[index]),
                residue_a=int(residue_a[index]),
                residue_b=int(residue_b[index]),
                label_a=label_a,
                label_b=label_b,
                atom_name_a=name_a,
                atom_name_b=name_b,
                separation=float(separation[index]),
                limit=float(limits[index]),
                message=message,
                provenance=provenance_of(int(residue_a[index]), int(residue_b[index])),
                chain_a=int(structure.chain_index[residue_a[index]]),
                chain_b=int(structure.chain_index[residue_b[index]]),
            )
        )

    violations.sort(key=lambda v: (v.residue_a, v.residue_b or -1, v.atom_a, v.atom_b or -1))
    atom_checked = checked & ~ca_pair
    atom_limits = (
        (float(limits[atom_checked].min()), float(limits[atom_checked].max()))
        if atom_checked.any()
        else None
    )
    return ClashReport(
        n_atoms=n_atoms,
        n_residues=structure.n_residues,
        n_ca_only_residues=int(ca_only.sum()),
        n_pairs_checked=int(checked.sum()),
        n_pairs_excluded=int(excluded.sum()),
        n_atoms_skipped=n_skipped,
        violations=tuple(violations),
        atom_limits=atom_limits,
        ca_clash_distance=ca_clash_distance,
        search_radius=float(search_radius),
        n_violations=n_violations,
        n_inherited=n_inherited,
        provenance_known=provenance_known,
    )
