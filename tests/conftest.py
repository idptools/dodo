"""Shared fixtures: an isolated cache for the whole run, and mmCIF files derived from the PDBs."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest

from dodo.io import read_pdb

_STRUCTURES = Path(__file__).resolve().parent / "data" / "structures"


@pytest.fixture(scope="session", autouse=True)
def _isolated_dodo_cache(tmp_path_factory: pytest.TempPathFactory) -> Iterator[None]:
    """Keep the test run out of the user's real DODO cache.

    Every ``rebuild`` and every ``target_dimensions`` call consults the per-user prediction cache
    (``~/Library/Caches/dodo`` or ``~/.cache/dodo``) and writes each new prediction back to it.
    Nothing here redirected that, so the suite read and wrote the developer's own cache, and --
    the part that matters for the tests -- an ALBATROSS-dependent assertion was answered from
    whatever earlier runs had stored there whenever the sequence was already in it, rather than
    computed.

    ``DODO_CACHE_DIR`` is the supported override (see :func:`dodo.io.fetch.default_cache_dir`);
    pointing it at a directory that lives for this session makes the run hermetic, and the
    download cache moves with it. A value that is ALREADY set is left alone: whoever exported it
    has chosen where the cache goes -- CI, or a developer keeping a warm scratch cache so that
    torch is not imported on every run -- and that choice already keeps the real one untouched.

    Session-scoped and autouse, so it is in place before the first test body runs. Tests that
    need the variable unset or set to something specific use ``monkeypatch``, which restores
    this value afterwards.
    """
    if os.environ.get("DODO_CACHE_DIR"):
        yield
        return
    os.environ["DODO_CACHE_DIR"] = str(tmp_path_factory.mktemp("dodo_cache"))
    try:
        yield
    finally:
        os.environ.pop("DODO_CACHE_DIR", None)


@pytest.fixture(scope="session")
def cif_from_pdb(tmp_path_factory: pytest.TempPathFactory) -> Callable[[str], Path]:
    """Make temporary mmCIF fixtures from the three canonical single-model PDB files.

    Atom fields come directly from the PDB columns, including alternate locations and ADP
    records, without using DODO's mmCIF writer. Label chain ids deliberately differ from author
    ids. SEQRES/DBREF metadata is taken from the independently tested PDB reader. This preserves
    the reader and validator checks without storing a second copy of each large structure.
    """
    directory = tmp_path_factory.mktemp("cif_from_pdb")

    def convert(stem: str) -> Path:
        if stem not in {"p300", "arf19", "6kn7"}:
            raise ValueError(f"No PDB-derived mmCIF fixture for {stem!r}.")
        target = directory / f"{stem}.cif"
        if target.exists():
            return target
        source = _STRUCTURES / f"{stem}.pdb"
        topology = read_pdb(source)
        lines = [f"data_{stem}", "#"]
        if topology.experimental_method:
            lines += [f"_exptl.method '{topology.experimental_method}'", "#"]
        lines += [
            "loop_",
            "_entity_poly.entity_id",
            "_entity_poly.pdbx_strand_id",
            "_entity_poly.pdbx_seq_one_letter_code_can",
        ]
        for index, chain in enumerate(topology.chains, start=1):
            assert chain.full_sequence, f"{source}: missing SEQRES for {chain.chain_id}"
            lines.append(f"{index} {chain.chain_id} {chain.full_sequence}")
        lines += [
            "#",
            "loop_",
            "_struct_ref.id",
            "_struct_ref.entity_id",
            "_struct_ref.db_name",
            "_struct_ref.pdbx_db_accession",
        ]
        for index, chain in enumerate(topology.chains, start=1):
            assert chain.uniprot_id, f"{source}: missing DBREF for {chain.chain_id}"
            lines.append(f"{index} {index} UNP {chain.uniprot_id}")
        lines += ["#", "loop_", "_struct_ref_seq.ref_id", "_struct_ref_seq.pdbx_strand_id"]
        lines += [f"{i} {chain.chain_id}" for i, chain in enumerate(topology.chains, start=1)]
        tags = (
            "group_PDB",
            "id",
            "type_symbol",
            "label_atom_id",
            "label_alt_id",
            "label_comp_id",
            "label_asym_id",
            "label_seq_id",
            "pdbx_PDB_ins_code",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
            "occupancy",
            "B_iso_or_equiv",
            "auth_seq_id",
            "auth_asym_id",
            "pdbx_PDB_model_num",
        )
        lines += ["#", "loop_", *(f"_atom_site.{tag}" for tag in tags)]
        labels = {chain.chain_id: f"label_{i}" for i, chain in enumerate(topology.chains)}
        for record in source.read_text().splitlines():
            if not record.startswith(("ATOM  ", "HETATM")):
                continue
            chain_id = record[21:22].strip()
            number = record[22:26].strip()
            fields = [
                record[:6].strip(),
                record[6:11].strip(),
                record[76:78].strip(),
                record[12:16].strip(),
                record[16:17].strip() or ".",
                record[17:20].strip(),
                labels[chain_id],
                number,
                record[26:27].strip() or "?",
                record[30:38].strip(),
                record[38:46].strip(),
                record[46:54].strip(),
                record[54:60].strip() or "1.00",
                record[60:66].strip() or "0.00",
                number,
                chain_id,
                "1",
            ]
            lines.append(" ".join(fields))
        lines.append("#")
        target.write_text("\n".join(lines) + "\n")
        return target

    return convert
