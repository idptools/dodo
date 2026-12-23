"""Command-line interface.

One command with subcommands, replacing v1's three separate console scripts
(``pdb-from-name``, ``pdb-from-pdb``, ``pdb-from-sequence``). Those were near-duplicate
argparse files whose shared flags had drifted apart -- ``-apr`` meant
``--attempts_per_region`` in two of them and ``--attempts_per_residue`` in the third, and the
README documented several defaults that disagreed with the code.

Startup cost is deliberate: nothing heavy is imported at module scope, so ``dodo --help``
does not pay for torch. The scientific dependencies load only when a subcommand that needs
them actually runs.

Exit status
-----------
One table, in one place, because the previous arrangement gave ``2`` three meanings -- findings
from ``validate``, a partial rebuild, and a mistyped flag (argparse's own default) -- so a script
testing ``$? -eq 2`` could not tell "the structure has problems" from "the command was wrong".

====  =============================================================================
0     success
1     error: unreadable input, a refused value, a failed build, an internal error
2     completed, but not clean: ``validate`` found something, or a region that
      matters was not rebuilt, or ``add-backbone`` left a residue without a backbone
64    the command line itself was wrong (``EX_USAGE`` in ``sysexits.h``)
130   interrupted (128 + SIGINT)
141   a reader went away (128 + SIGPIPE, what a tool killed by the signal reports)
====  =============================================================================

What 141 means depends on which stream lost its reader, because the two carry different things:

* **stdout** carries results -- ``dodo regions x.pdb | head -1``. Nobody is left to give them
  to, so the command stops at once.
* **stderr** carries commentary on the run -- ``dodo rebuild x.pdb -o y.pdb 2>&1 | head -3``.
  A reader who stops listening does not stop the run: the command says nothing more, finishes,
  and writes its output exactly as it would have, whether the reader left before the build or
  during the summary. It then exits 141 where it would have exited 0, and with its own status
  (1, 2 or 64) where that says more than "nobody was reading".
"""

from __future__ import annotations

import argparse
import math
import os
import re
import sys
import warnings
from typing import TYPE_CHECKING, NoReturn

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import Callable, Sequence
    from pathlib import Path

    from .regions import RegionAssignment
    from .structure import Structure

#: Modes and the multiplier each one is, duplicated here so ``--help`` needs no heavy import.
#: ``test_cli`` asserts this equals :data:`dodo.constants.MODES`, names, numbers and order.
_MODES = {
    "super_compact": 0.4,
    "compact": 0.7,
    "normal": 1.0,
    "predicted": 1.0,
    "expanded": 1.3,
    "super_expanded": 1.6,
    "max_expansion": 2.0,
}
_MODE_CHOICES = tuple(_MODES)
_STRATEGY_CHOICES = ("auto", "density", "contact", "plddt")
_ENGINE_CHOICES = ("walk",)
#: Rigid-unit modes. Duplicated as strings for the same reason as the modes above: ``--help``
#: must not import the pipeline. ``test_cli`` asserts these stay in step with ``_UNIT_MODES``
#: -- a test that did not exist while this comment claimed it did, which is how ``chains`` came
#: to be documented, supported by the pipeline, and rejected here.
_UNIT_CHOICES = ("auto", "predicted", "experimental", "chains", "none")

#: Interface defaults, duplicated into the help text for the same reason. Asserted equal to the
#: real constants by ``test_cli``.
_INTERFACE_CONTACT_RADIUS = 5.0
_INTERFACE_MIN_RESIDUE_PAIRS = 3

#: Longest CA-CA separation `add-backbone` still treats as a virtual bond, duplicated from
#: :data:`dodo.construct.ca_trace.DEFAULT_BREAK_DISTANCE` for the same reason; asserted equal
#: by the test suite.
_DEFAULT_BREAK_DISTANCE = 4.953

#: The levels ``add-backbone --adjust-ca`` takes, the default first, duplicated from
#: :data:`dodo.construct.ca_adjust.ADJUST_LEVELS` for the same reason; asserted equal by the
#: test suite.
_ADJUST_CA_LEVELS = ("repair", "strict", "off")

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_FINDINGS = 2
EXIT_USAGE = 64
EXIT_INTERRUPTED = 130
EXIT_BROKEN_PIPE = 141

#: What the structure writers can produce, as the suffix left once a trailing ``.gz`` is peeled
#: -- the same rule :func:`dodo.io.write_structure` dispatches on. ``rebuild``, ``fetch`` and
#: ``sequence`` write these and nothing else.
_STRUCTURE_SUFFIXES = (".pdb", ".ent", ".cif", ".mmcif")
_CIF_SUFFIXES = (".cif", ".mmcif")
_XTC_SUFFIX = ".xtc"

#: Where an internal error should be reported.
_ISSUES_URL = "https://github.com/idptools/dodo/issues"

#: The first four bytes of every XTC file: the magic number 1995 as a big-endian integer.
_XTC_MAGIC = b"\x00\x00\x07\xcb"

#: A frame selection that begins with a minus sign: ``-2:``, ``-3:-1``, ``-1,0``, ``-4::2``.
#: Only signs, digits, colons, commas and spaces, and at least one of the last three kinds, so
#: that a real option (``-q``) and a lone ``-`` are never mistaken for one.
_SIGNED_SELECTION = re.compile(r"-(?=.*[\d:,])[\d:,+\-\s]*")

#: Python keyword arguments whose command-line flag has a different stem, as
#: ``keyword -> argparse dest``. Everything else maps by name; see :func:`_flag_wording`.
_KEYWORD_ALIASES = {
    "n_models": "models",
    "topology_path": "topology_out",
    "interface_contact_radius": "contact_radius",
    "interface_min_residue_pairs": "min_residue_pairs",
}

#: ``keyword=value`` as it appears in a message written for a Python caller. The lookbehind keeps
#: it off anything that is part of a path, a dotted name or an existing ``--flag=value``; an
#: unquoted value may not end in punctuation, so a sentence's full stop is left where it was. A
#: quoted value may hold spaces -- ``topology_path='My Drive/run.pdb'`` -- and is taken whole.
_KEYWORD_VALUE = re.compile(
    r"(?<![\w./\\-])([a-z][a-z0-9_]*)="
    r"(True|False|None|'[^'\n]*'|\"[^\"\n]*\"|[A-Za-z0-9_.+-]*[A-Za-z0-9_])"
)
#: ``keyword=`` with nothing after it, the way prose names a parameter: "with fasta= (or ...)".
_KEYWORD_ALONE = re.compile(r"(?<![\w./\\-])([a-z][a-z0-9_]*)=(?=[\s),;:]|$)")
#: A bare ``snake_case`` word. Only words with an underscore are considered, because those are
#: never ordinary English: ``topology_path`` is unmistakably a parameter name, ``units`` is not.
#: The lookarounds keep it off file names (``fill_missing.pdb``, ``dir/fill_missing``).
_SNAKE_WORD = re.compile(r"(?<![\w./\\=-])([a-z][a-z0-9]*(?:_[a-z0-9]+)+)(?![\w=(/\\]|\.\w)")
#: A flag followed by a parenthesis that only repeats it. Some library messages already name the
#: flag beside the keyword -- "lock_intra_chain_interfaces=True (--lock-intra-chain-interfaces on
#: the command line)" -- and once the keyword has become the flag, the aside says it twice. The
#: value inside the aside is one word, or anything at all when "on the command line" closes it:
#: only then is the aside known to be a command and not a remark that begins with a flag.
_REPEATED_FLAG = re.compile(
    r"(--[a-z][a-z0-9-]*(?: (?:'[^'\n]*'|\"[^\"\n]*\"|[^\s()]+))?) "
    r"\((?:or )?"
    r"(--[a-z][a-z0-9-]*(?: [^\s()]+| [^()\n]+?(?= on the command line\)))?)"
    r"(?: on the command line)?\)"
)


class _Parser(argparse.ArgumentParser):
    """``ArgumentParser`` whose usage errors exit with :data:`EXIT_USAGE` rather than 2.

    The one place the status of a mistyped command line is decided. Subparsers inherit it,
    because ``add_subparsers`` builds them with the class of the parser it was called on.
    """

    #: Subcommand name -> its parser, filled in by :func:`_build_parser`.
    subcommands: dict[str, _Parser]

    #: Destinations of this parser's options whose VALUE may begin with a minus sign. See
    #: :func:`_attach_signed_values`.
    signed_values: frozenset[str] = frozenset()

    def error(self, message: str) -> NoReturn:
        """Print the usage line and the reason to stderr, then exit ``EXIT_USAGE``."""
        self.print_usage(sys.stderr)
        self.exit(EXIT_USAGE, f"{self.prog}: error: {message}\n")


def _whole_number(minimum: int) -> Callable[[str], int]:
    """Return an argparse ``type`` accepting an integer no smaller than ``minimum``.

    Refusing the value here, rather than letting it travel into the build, is what turns
    ``--seed -5`` from a numpy traceback into one line naming the flag.
    """

    def parse(text: str) -> int:
        try:
            value = int(text)
        except ValueError:
            raise argparse.ArgumentTypeError(f"expected a whole number, got {text!r}") from None
        if value < minimum:
            raise argparse.ArgumentTypeError(f"must be at least {minimum}, got {value}")
        return value

    return parse


def _positive_number(text: str) -> float:
    """Argparse ``type`` for a distance: finite and greater than zero.

    ``float`` alone accepts ``nan``, ``inf`` and negatives. A negative contact radius did not
    fail -- it came back with a different, non-empty set of "contacts" and locked units on them.
    """
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected a number, got {text!r}") from None
    if not math.isfinite(value) or value <= 0.0:
        raise argparse.ArgumentTypeError(f"must be a finite number greater than 0, got {text}")
    return value


def _add_debug_argument(parser: argparse.ArgumentParser) -> None:
    """Accept ``--debug`` after the subcommand as well as before it.

    ``SUPPRESS`` as the default is what makes the two positions compose: a subparser otherwise
    writes its own default over whatever the top-level parser already parsed, so
    ``dodo --debug rebuild ...`` would be silently switched back off.
    """
    parser.add_argument(
        "--debug", action="store_true", default=argparse.SUPPRESS, help=argparse.SUPPRESS
    )


def _add_interface_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the interface thresholds, shared by ``units`` and ``rebuild``.

    Shared on purpose. ``dodo units`` exists so the grouping can be seen and corrected before a
    build is spent on it; a threshold the preview accepts and the build cannot be given is a
    preview of something that will not happen.
    """
    parser.add_argument(
        "--min-residue-pairs",
        type=_whole_number(1),
        default=_INTERFACE_MIN_RESIDUE_PAIRS,
        metavar="N",
        help=(
            f"residue-residue contacts at which two folded domains are locked together "
            f"(default: {_INTERFACE_MIN_RESIDUE_PAIRS})"
        ),
    )
    parser.add_argument(
        "--contact-radius",
        type=_positive_number,
        default=_INTERFACE_CONTACT_RADIUS,
        metavar="A",
        help=f"heavy-atom contact distance in Angstroms (default: {_INTERFACE_CONTACT_RADIUS})",
    )


def _add_missing_residue_arguments(parser: argparse.ArgumentParser) -> None:
    """Add reference-sequence options shared by rebuild and its units preview."""
    parser.add_argument(
        "--fasta",
        metavar="PATH",
        help=(
            "FASTA giving the full-length sequence of each chain. Any residue the reference "
            "says is there and the structure does not model is treated as disordered, inserted "
            "and rebuilt -- which is what makes a crystal or cryo-EM structure usable, since "
            "what those leave out is usually the disordered region. Headers may name chains the "
            "RCSB way ('|Chains A[auth X]|') or simply as '>X'; a chain the headers do not name "
            "is matched on its sequence instead"
        ),
    )
    parser.add_argument(
        "--fill-missing",
        action="store_true",
        help=(
            "for chains no --fasta record covers, fall back to the sequence the file itself "
            "declares (SEQRES, or mmCIF _entity_poly). Off by default because it changes what "
            "gets built for any file carrying a SEQRES record"
        ),
    )


def _add_common_build_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the flags shared by every building subcommand, defined once."""
    parser.add_argument(
        "-o",
        "--out",
        required=True,
        help=(
            "output path; the extension chooses the format: .pdb or .ent write PDB, .cif or "
            ".mmcif write mmCIF, and either may be followed by .gz. Any other name is refused "
            "before anything is built, as is a path that cannot be written or that is one of "
            "the input files"
        ),
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help=(
            "do not read or write DODO's per-user cache at all. Only ALBATROSS predictions are "
            "cached by default (about 116 bytes each, and a hit avoids importing torch, worth "
            "1.5 s); a structure downloaded by `dodo fetch` is kept only when that command is "
            "given --cache-structures. This disables both, as does DODO_NO_CACHE=1"
        ),
    )
    parser.add_argument(
        "-m",
        "--mode",
        default="predicted",
        choices=_MODE_CHOICES,
        help=(
            "target dimension of a rebuilt region, as a multiplier on its ALBATROSS-predicted "
            "end-to-end distance: "
            + ", ".join(f"{name} {factor:g}x" for name, factor in _MODES.items())
            + " (default: predicted)"
        ),
    )
    parser.add_argument(
        "-n",
        "--models",
        type=_whole_number(1),
        default=1,
        metavar="N",
        help=(
            "number of models to write. The folded domains are arranged once and every model "
            "shares that arrangement. A terminal IDR draws its own end-to-end distance for "
            "each model; a region held between folded residues at both ends, a linker or a "
            "loop, has its span set by them and differs from model to model in its path "
            "(default: 1)"
        ),
    )
    parser.add_argument(
        "-e",
        "--engine",
        default="walk",
        choices=_ENGINE_CHOICES,
        help="conformation engine (default: walk)",
    )
    # Backbone placement for REBUILT regions is --backbone, below. Side-chain placement is not in
    # 2.0 at all, and there is no flag for it.
    #
    # v1's ``all_atom`` and ``sidechains`` keyword arguments are gone rather than hidden. In the 2.0
    # development tree ``rebuild(all_atom=True)`` was a silent no-op -- byte-identical output --
    # while ``build_from_sequence(all_atom=True)`` raised. A flag that lies is worse than no flag.
    #
    # Note this is NOT the same feature as v1's "all atom" option, which meant *keeping* every
    # atom of the regions DODO does not rebuild. v2 does that unconditionally: folded domains
    # retain their full atomic detail and only rebuilt regions are reduced to alpha carbons.
    parser.add_argument(
        "--seed",
        type=_whole_number(0),
        default=None,
        metavar="N",
        help="random seed, a whole number of 0 or more; makes output reproducible",
    )
    # v1 parity. These were `-f/--no_FD_atoms` and `-b/--beta_for_FD_IDR` on pdb-from-pdb and
    # pdb-from-name. Both behaviours already existed in v2's writer but had no command line, which
    # would have forced anyone with a shell script using them to rewrite it in Python.
    parser.add_argument(
        "--backbone",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "place N, C and O on the rebuilt regions, inferred from the alpha carbons alone "
            "(default: on; with --no-backbone the rebuilt regions are the same alpha carbons "
            "and nothing more). Where a rebuilt region meets a residue that was kept, the "
            "region's end residue is pinned to the folded residue beside it -- the first where "
            "that residue's own atoms dictate, the last on the small circle the next folded "
            "residue allows -- and the peptide across the seam is built planar and trans, with "
            "exact bond lengths. A seam that could not be built to real peptide geometry is "
            "reported in the summary with what is outside tolerance: the C-N bond, either bond "
            "angle, omega or the O...N contact"
        ),
    )
    parser.add_argument(
        "--ca-only",
        action="store_true",
        help=(
            "write alpha carbons only, for the folded domains too (v1's -f/--no_FD_atoms). "
            "By default the regions DODO does not rebuild keep every atom they arrived with"
        ),
    )
    parser.add_argument(
        "-b",
        "--annotate-regions",
        action="store_true",
        help=(
            "encode each residue's region type in the B-factor column so a viewer can colour "
            "by it (v1's -b/--beta_for_FD_IDR)"
        ),
    )
    parser.add_argument(
        "--no-conect",
        action="store_true",
        help=(
            "omit the connectivity records: CONECT in PDB, _struct_conn in mmCIF. Not "
            "recommended for alpha-carbon-only output (--no-backbone, --ca-only): alpha carbons "
            "are 3.8 A apart, past the distance at which VMD and PyMOL draw a bond on their "
            "own, so without the records such a region renders as disconnected dots"
        ),
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="suppress the per-region report, the progress indicator and DODO's notes",
    )
    _add_debug_argument(parser)


def _build_parser() -> _Parser:
    parser = _Parser(
        prog="dodo",
        description=(
            "Rebuild the disordered regions of a predicted protein structure so they adopt "
            "realistic polymer dimensions."
        ),
        epilog=(
            "Exit status: 0 success; 1 error; 2 completed but not clean (validate found "
            "something, or part of the structure was not rebuilt); 64 the command line was "
            "wrong; 130 interrupted; 141 whatever was reading the output went away."
        ),
    )
    parser.add_argument("--version", action="store_true", help="print the version and exit")
    parser.add_argument(
        "--debug",
        action="store_true",
        help=(
            "if DODO hits an internal error, show the full Python traceback instead of a "
            "one-line summary. Accepted before or after the subcommand; DODO_DEBUG=1 in the "
            "environment does the same"
        ),
    )
    subparsers = parser.add_subparsers(dest="command", metavar="COMMAND")

    rebuild_parser = subparsers.add_parser(
        "rebuild",
        help="rebuild the IDRs of a local PDB or mmCIF file",
        description="Rebuild the disordered regions of a structure file.",
    )
    rebuild_parser.add_argument("structure", help="path to a PDB or mmCIF file (.gz accepted)")
    rebuild_parser.add_argument(
        "-s",
        "--strategy",
        default="auto",
        choices=_STRATEGY_CHOICES,
        help=(
            "how folded residues are told from disordered ones. auto decides chain by chain: "
            "density, DODO's original all-atom density score, for a chain that has side chains, "
            "and contact, a burial score from the alpha carbons alone, for a chain that has "
            "none. plddt reads AlphaFold's confidence from the B-factor column and is used only "
            "when asked for (default: auto)"
        ),
    )
    _add_missing_residue_arguments(rebuild_parser)
    rebuild_parser.add_argument(
        "--units",
        default="auto",
        choices=_UNIT_CHOICES,
        help=(
            "which folded domains must move together, so a multi-chain complex survives the "
            "rebuild. 'predicted' repositions domains joined by a linker (an AlphaFold model's "
            "inter-domain arrangement is arbitrary) while holding contacts across chains; "
            "'experimental' neither moves nor rebuilds anything that arrived with coordinates, "
            "so it builds only the residues filled in with --fasta or --fill-missing; 'auto' "
            "picks between them from the file's declared method and whether residues are "
            "missing from it, and says which it chose; 'chains' holds "
            "the folded domains of every chain where they are, as 'experimental' does, but "
            "still rebuilds the disordered regions the file models; 'none' keeps only the "
            "covalent rules (default: auto)"
        ),
    )
    rebuild_parser.add_argument(
        "--lock-intra-chain-interfaces",
        action="store_true",
        help=(
            "also hold together two folded domains of the SAME chain that touch. Off by "
            "default: that arrangement is what folded-domain repositioning exists to re-sample"
        ),
    )
    _add_interface_arguments(rebuild_parser)
    _add_common_build_arguments(rebuild_parser)

    fetch_parser = subparsers.add_parser(
        "fetch",
        help="download a structure from the AlphaFold database and rebuild it",
        description=(
            "Resolve a UniProt accession or protein name, download its AlphaFold model, and "
            "rebuild its disordered regions."
        ),
    )
    fetch_parser.add_argument(
        "target", help="UniProt accession (e.g. P04637) or a protein name (e.g. 'human p53')"
    )
    fetch_parser.add_argument(
        "-s",
        "--strategy",
        default="auto",
        choices=_STRATEGY_CHOICES,
        help="how folded residues are told from disordered ones; see 'dodo rebuild --help' "
        "(default: auto)",
    )
    fetch_parser.add_argument(
        "--cache-structures",
        action="store_true",
        help=(
            "keep the downloaded structure in DODO's per-user cache so a repeat fetch of the "
            "same accession skips the download. Off by default: a cached model averages 0.25 MB "
            "and the largest measured is 1.51 MB, which accumulates silently on disk, so keeping "
            "them is your choice to make rather than DODO's to make for you"
        ),
    )
    _add_common_build_arguments(fetch_parser)
    sequence_parser = subparsers.add_parser(
        "sequence",
        help="build coordinates for a disordered sequence, with no input structure",
        description="Build a disordered region from sequence alone.",
    )
    sequence_parser.add_argument("sequence", help="one-letter amino acid sequence")
    _add_common_build_arguments(sequence_parser)

    regions_parser = subparsers.add_parser(
        "regions",
        help="report the folded domains and IDRs of a structure without rebuilding it",
        description=(
            "Identify and print regions. Useful for checking what DODO thinks your structure "
            "looks like before spending time rebuilding it."
        ),
    )
    regions_parser.add_argument("structure", help="path to a PDB or mmCIF file (.gz accepted)")
    regions_parser.add_argument(
        "-s",
        "--strategy",
        default="auto",
        choices=_STRATEGY_CHOICES,
        help="how folded residues are told from disordered ones; see 'dodo rebuild --help' "
        "(default: auto)",
    )
    regions_parser.add_argument(
        "--scores", action="store_true", help="also print the per-residue score profile"
    )
    regions_parser.add_argument(
        "-q", "--quiet", action="store_true", help="suppress the progress indicator"
    )
    _add_debug_argument(regions_parser)

    units_parser = subparsers.add_parser(
        "units",
        help="report which folded domains DODO will hold rigid together, without rebuilding",
        description=(
            "Print the rigid units and the interfaces behind them. Worth running before a "
            "complex rebuild: unit detection is a judgement call on real data, and this is how "
            "you see and correct the grouping before spending a build on it."
        ),
    )
    units_parser.add_argument("structure", help="path to a PDB or mmCIF file (.gz accepted)")
    units_parser.add_argument(
        "-s",
        "--strategy",
        default="auto",
        choices=_STRATEGY_CHOICES,
        help="how folded residues are told from disordered ones; see 'dodo rebuild --help' "
        "(default: auto)",
    )
    units_parser.add_argument(
        "--units",
        default="auto",
        choices=_UNIT_CHOICES,
        help="which folded domains must move together; see 'dodo rebuild --help' (default: auto)",
    )
    _add_missing_residue_arguments(units_parser)
    units_parser.add_argument(
        "--lock-intra-chain-interfaces", action="store_true", help="see 'dodo rebuild --help'"
    )
    _add_interface_arguments(units_parser)
    units_parser.add_argument(
        "-q", "--quiet", action="store_true", help="suppress the progress indicator"
    )
    _add_debug_argument(units_parser)

    validate_parser = subparsers.add_parser(
        "validate",
        help="check a structure's bond lengths, clashes and CONECT records",
        description=(
            "Validate structural geometry against reference bond lengths measured across 23,587 "
            "AlphaFold structures. Works on DODO output and on any other PDB or mmCIF file."
        ),
    )
    validate_parser.add_argument(
        "structure",
        help=(
            "path to a PDB or mmCIF file (.gz accepted). Every model in the file is checked, "
            "and the file fails if any one of them does. CONECT records are checked whenever "
            "the file is PDB format, whatever it is called; mmCIF has none, and the report says "
            "so rather than leaving the check out silently"
        ),
    )
    validate_parser.add_argument(
        "--max-findings",
        type=_whole_number(0),
        default=10,
        metavar="N",
        help="findings to print per check; 0 prints the counts alone (default: 10)",
    )
    validate_parser.add_argument(
        "--no-clashes", action="store_true", help="skip the steric clash check"
    )
    validate_parser.add_argument(
        "--no-bonds", action="store_true", help="skip the bond-length check"
    )
    _add_debug_argument(validate_parser)

    backbone_parser = subparsers.add_parser(
        "add-backbone",
        help="place N, C and O on an alpha-carbon-only model, or on every frame of its trajectory",
        description=(
            "Build the backbone of a coarse-grained model from its alpha carbons alone. N, C and "
            "O are inferred for every residue, chain by chain, with the same placement and "
            "refinement DODO applies to the regions it rebuilds. An alpha carbon stays exactly "
            "where it is unless no backbone can be built on it -- bonded neighbours a distance "
            "apart that no peptide spans, say -- in which case it is moved by the least that "
            "makes one possible, and the summary says how many moved and how far (see "
            "--adjust-ca). Give a GROMACS .xtc trajectory over the same atoms to build one "
            "model per frame."
        ),
    )
    backbone_parser.add_argument(
        "structure",
        help=(
            "path to a PDB or mmCIF file holding the alpha carbons (.gz accepted). Atoms other "
            "than alpha carbons are dropped; residues without one are left out. A multi-model "
            "file is an ensemble: every model gets a backbone and the output has one MODEL each"
        ),
    )
    backbone_parser.add_argument(
        "-t",
        "--trajectory",
        metavar="XTC",
        help=(
            "GROMACS .xtc trajectory over the structure's atoms; one model is built per frame and "
            "the structure file supplies the topology only. Needs xtclib (pip install xtclib)"
        ),
    )
    backbone_parser.add_argument(
        "--frames",
        metavar="SPEC",
        help=(
            "which frames to build -- of the trajectory with -t, of the file's models otherwise "
            "-- 0-based: START:STOP[:STEP] with any part omitted (::10 keeps every tenth), or a "
            "comma-separated list (0,5,17). Negative values count from the end, so -2: is the "
            "last two (default: all)"
        ),
    )
    backbone_parser.signed_values = frozenset({"frames"})
    backbone_parser.add_argument(
        "-j",
        "--workers",
        type=_whole_number(1),
        metavar="N",
        help=(
            "processes to build frames in, 1 or more; never more are started than there are "
            "frames. Frames are independent, so the result is identical whatever the count. "
            "Default: decided from the amount of work -- built in this process when the frames "
            "are few or small, otherwise in one process per CPU; 1 forces serial"
        ),
    )
    backbone_parser.add_argument(
        "-o",
        "--out",
        required=True,
        help=(
            "output path; .pdb or .ent write PDB, .cif or .mmcif write mmCIF (either may be "
            "followed by .gz), and .xtc writes a trajectory plus a topology beside it (see "
            "--topology-out). Any other name is refused before anything is built. A run over a "
            "trajectory or a multi-model file writes one MODEL per frame"
        ),
    )
    backbone_parser.add_argument(
        "--topology-out",
        metavar="PATH",
        help=(
            "where to write the topology when -o is an .xtc: a structure file holding the first "
            "frame, PDB or mmCIF by its extension (default: the .xtc path with .pdb in its "
            "place). Only meaningful with an .xtc output, and refused otherwise. A file already "
            "at the default path is not overwritten unless you name it here: it is a path you "
            "did not type, and it may be the multi-model PDB of an earlier run"
        ),
    )
    backbone_parser.add_argument(
        "--no-refine",
        action="store_true",
        help=(
            "skip the refinement of bond angles, dihedrals and steric clashes that follows "
            "placement. Faster and measurably less accurate. Placement alone gives exact bond "
            "lengths wherever a peptide unit can span the virtual bond; refinement lets the C-N "
            "bond absorb irregularity in the alpha-carbon spacing (see the guide)"
        ),
    )
    backbone_parser.add_argument(
        "--adjust-ca",
        choices=_ADJUST_CA_LEVELS,
        default=_ADJUST_CA_LEVELS[0],
        metavar="LEVEL",
        help=(
            "whether alpha carbons are moved before the backbone is built. 'repair' (the "
            "default) moves only those no backbone can be built on: bonded neighbours a "
            "distance apart that no peptide spans, an angle that leaves N-CA-C no sound value, "
            "two unbonded alpha carbons on top of each other. A sound trace is not touched. "
            "'strict' also brings every spacing and angle into the range real structures keep "
            "to, for the output of a generative model; it moves real structures slightly. "
            "'off' moves nothing, whatever the trace holds"
        ),
    )
    cut = backbone_parser.add_mutually_exclusive_group()
    cut.add_argument(
        "--break-distance",
        type=_positive_number,
        default=_DEFAULT_BREAK_DISTANCE,
        metavar="A",
        help=(
            "consecutive alpha carbons further apart than this in every frame are not bonded, so "
            "the chain is cut between them and no peptide unit is built across "
            f"(default: {_DEFAULT_BREAK_DISTANCE}, 1.3x the 3.81 A virtual bond)"
        ),
    )
    cut.add_argument(
        "--no-break-on-distance",
        action="store_true",
        help="never cut a chain on alpha-carbon distance; trust the residue numbering alone",
    )
    backbone_parser.add_argument(
        "--ignore-numbering",
        action="store_true",
        help=(
            "never cut a chain where residue numbers are not consecutive; trust the coordinates "
            "alone. For files whose numbering carries no meaning"
        ),
    )
    backbone_parser.add_argument(
        "--xtc-precision",
        type=_positive_number,
        default=1000.0,
        metavar="P",
        help=(
            "quantisation of .xtc output: coordinates are stored to 1/P nm, so the default 1000 "
            "keeps 0.01 A and 10000 keeps 0.001 A at a larger file (default: 1000, GROMACS's own)"
        ),
    )
    backbone_parser.add_argument(
        "--no-conect",
        action="store_true",
        help=(
            "omit CONECT records from PDB output, the topology of an .xtc included. Not "
            "recommended; see 'dodo rebuild --help'"
        ),
    )
    backbone_parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="suppress the report, its notes and the progress indicator",
    )
    _add_debug_argument(backbone_parser)

    parser.subcommands = dict(subparsers.choices)
    return parser


def _attach_signed_values(parser: _Parser, arguments: Sequence[str]) -> list[str]:
    """Join ``--frames -2:`` into ``--frames=-2:`` before argparse sees it.

    argparse decides what each word is before it looks at what the option before it expects, and
    a word that starts with ``-`` is an option unless it is a plain negative number. So ``-1``
    was accepted as a frame selection and ``-2:``, ``-3:-1``, ``-1,0`` and ``-4::2`` were not:
    each ended in "expected one argument", although the help says negative values count from the
    end. The ``--option=value`` spelling has never had the problem, so the fix is to write that
    spelling for the user.

    Only for the options a parser lists in ``signed_values``, and only when the next word can
    be nothing but such a value (:data:`_SIGNED_SELECTION`), so ``--frames -q`` is still the
    missing-argument error it should be and every other option parses exactly as before. An
    abbreviated option (``--fr``) is recognised by argparse's own rule: a prefix of exactly one
    option.
    """
    words = list(arguments)
    command = next((index for index, word in enumerate(words) if not word.startswith("-")), None)
    if command is None:
        return words
    subparser = parser.subcommands.get(words[command])
    if subparser is None or not subparser.signed_values:
        return words

    options = {
        option: action
        for action in subparser._actions  # see _flag_wording on why there is no public way
        for option in action.option_strings
    }

    def destination(word: str) -> str | None:
        if word in options:
            return options[word].dest
        if not word.startswith("--") or "=" in word:
            return None
        matches = {id(a): a for option, a in options.items() if option.startswith(word)}
        return next(iter(matches.values())).dest if len(matches) == 1 else None

    joined = words[: command + 1]
    index = command + 1
    while index < len(words):
        word = words[index]
        if word == "--":
            joined += words[index:]
            break
        following = words[index + 1] if index + 1 < len(words) else None
        if (
            following is not None
            and destination(word) in subparser.signed_values
            and _SIGNED_SELECTION.fullmatch(following)
        ):
            joined.append(f"{word}={following}")
            index += 2
        else:
            joined.append(word)
            index += 1
    return joined


def _refuse_trajectory(path: str, *, command: str) -> None:
    """Refuse an XTC trajectory given where a structure file belongs, and say where it goes.

    A trajectory has coordinates and no atom names, so the structure readers found nothing in
    one and said so in their own terms: "No polymer atoms found in model 1 of run.xtc", or that
    it was "neither PDB nor mmCIF". True, and no help to someone who has simply put the
    trajectory first. Recognised by the name or by the format's magic number, before any reader
    is involved.
    """
    from .exceptions import UnsupportedFormatError

    try:
        with open(path, "rb") as handle:
            is_xtc = path.lower().endswith(_XTC_SUFFIX) or handle.read(4) == _XTC_MAGIC
    except OSError:
        return  # not there, or not readable: the reader says which, better than this could
    if not is_xtc:
        return
    place = (
        "Give the structure it was written over first and the trajectory with -t"
        if command == "add-backbone"
        else f"`dodo {command}` reads a PDB or mmCIF structure. To put a backbone on every "
        f"frame of an alpha-carbon trajectory, give `dodo add-backbone` the structure it was "
        f"written over and the trajectory with -t"
    )
    raise UnsupportedFormatError(
        f"{path} is an XTC trajectory: it holds coordinates and no atom names, so it cannot be "
        f"read as a structure. {place}: dodo add-backbone TOPOLOGY.pdb -t {path} -o OUT.pdb"
    )


def _notes_on(report: object, models: Sequence[Structure]) -> list[str]:
    """Every note a report and its models carry right now, the report's own first."""
    notes = [str(note) for note in getattr(report, "notes", ())]
    for model in models:
        notes += [str(note) for note in model.notes]
    return notes


def _notes_added(before: Sequence[str], after: Sequence[str]) -> list[str]:
    """Return the notes that appeared between two :func:`_notes_on` snapshots, each one once.

    The summary is printed before the file is written, so whatever the writer itself had to
    decide -- chain ids renamed to fit the PDB format's one-character column, blank ids given
    letters -- was never shown to anyone: the file simply came out with different chain ids
    than the input had. A writer records such a decision as a note, on the model it wrote and,
    for ``add-backbone``, on the report; diffing the notes around the write finds it wherever it
    was put, and listing each text once keeps a note recorded in both places, or on every model
    of an ensemble, from being printed over and over.
    """
    from collections import Counter

    seen = Counter(before)
    added: list[str] = []
    for note in after:
        if seen[note] > 0:
            seen[note] -= 1
        elif note not in added:
            added.append(note)
    return added


def _env_flag(name: str) -> bool:
    """Whether an on/off environment variable is switched on, read the way ``DODO_NO_CACHE`` is."""
    return os.environ.get(name, "").strip().lower() not in ("", "0", "false", "no")


def _unchanged(text: str) -> str:
    return text


def _long_flag(action: argparse.Action, *, negative: bool = False) -> str:
    """Return the ``--long`` spelling of an option; for an on/off pair, the half asked for."""
    longs = [option for option in action.option_strings if option.startswith("--")]
    if isinstance(action, argparse.BooleanOptionalAction):
        for option in longs:
            if option.startswith("--no-") is negative:
                return option
    return longs[0] if longs else action.option_strings[0]


def _unquoted(value: str) -> str:
    """Return a value without the quotes Python's ``repr`` put around it."""
    return value.strip("\"'")


def _has_space(value: str) -> bool:
    return any(character.isspace() for character in value)


def _flag_wording(parser: argparse.ArgumentParser | None) -> Callable[[str], str]:
    """Return a function that rewrites Python keyword hints as this subcommand's flags.

    DODO's reports and errors are written by the library, for a Python caller: "Pass
    lock_intra_chain_interfaces=True to hold them too". Printed by the command line that advice
    is unusable as written, and the reader has to guess that it means
    ``--lock-intra-chain-interfaces``. The table is built from the subcommand's own argparse
    options rather than typed out, so a flag added later is covered without anyone remembering
    this function exists:

    * ``keyword=value`` becomes ``--flag value``; for a switch, ``keyword=True`` becomes
      ``--flag`` and ``keyword=False`` becomes ``without --flag``; for a ``--no-x`` switch the
      Python spelling ``x=False`` becomes ``--no-x``;
    * ``keyword=`` on its own, and a bare ``snake_case`` parameter name, become the flag;
    * an aside that then merely repeats the flag -- "(or --fasta)" -- is dropped, and one that
      repeats it with the value it was named without -- "--topology-out (--topology-out NAME.cif
      on the command line)" -- replaces it.

    A keyword this subcommand has no flag for is left exactly as written -- ``require_all=False``
    is still true of the Python API, and inventing a flag for it would be worse than the jargon.
    """
    if parser is None:
        return _unchanged

    # argparse offers no public way to enumerate a parser's options. ``_actions`` is the list
    # ``format_help`` itself walks, and has been since the module was written.
    table: dict[str, tuple[str, argparse.Action]] = {}
    for action in parser._actions:
        if not action.option_strings:
            continue
        if isinstance(action, argparse.BooleanOptionalAction):
            table[action.dest] = ("toggle", action)
        elif action.nargs == 0 and action.const is True:
            table[action.dest] = ("switch", action)
        elif action.nargs != 0:
            table[action.dest] = ("value", action)
    for dest, (kind, action) in list(table.items()):
        if kind == "switch" and dest.startswith("no_"):
            table.setdefault(dest[3:], ("off-switch", action))
    for keyword, dest in _KEYWORD_ALIASES.items():
        if dest in table:
            table.setdefault(keyword, table[dest])

    def keyword_value(match: re.Match[str]) -> str:
        entry = table.get(match.group(1))
        if entry is None:
            return match.group(0)
        kind, action = entry
        value = match.group(2)
        if kind == "toggle" and value in ("True", "False"):
            return _long_flag(action, negative=value == "False")
        if kind == "switch" and value in ("True", "False"):
            return _long_flag(action) if value == "True" else f"without {_long_flag(action)}"
        if kind == "off-switch" and value == "False":
            return _long_flag(action)
        if kind == "value" and value != "None":
            # Python's quotes come off a value that is one shell word and stay on one that is
            # not: `--topology-out 'My Drive/run.pdb'` can be pasted, without them it cannot.
            bare = _unquoted(value)
            return f"{_long_flag(action)} {bare if bare and not _has_space(bare) else value}"
        return match.group(0)

    def bare_name(match: re.Match[str]) -> str:
        entry = table.get(match.group(1))
        if entry is None or entry[0] == "off-switch":
            return match.group(0)
        return _long_flag(entry[1])

    def repeated_flag(match: re.Match[str]) -> str:
        named, repeated = match.group(1), match.group(2)
        flag, _, value = named.partition(" ")
        again, _, again_value = repeated.partition(" ")
        if again != flag:
            return match.group(0)
        if not again_value or _unquoted(again_value) == _unquoted(value):
            return named
        # "with --topology-out (--topology-out NAME.cif on the command line)": the aside is the
        # same flag said more usefully, so it is the one kept. Two DIFFERENT values are two
        # pieces of information and both stay.
        return repeated if not value else match.group(0)

    def reword(text: str) -> str:
        text = _KEYWORD_VALUE.sub(keyword_value, text)
        text = _KEYWORD_ALONE.sub(bare_name, text)
        text = _SNAKE_WORD.sub(bare_name, text)
        return _REPEATED_FLAG.sub(repeated_flag, text)

    return reword


class _Console:
    """Where every line the command line prints goes through.

    Three jobs. The first is ordering: stdout is block-buffered whenever it is a pipe or a file
    and stderr never is, so ``dodo regions x.pdb > log 2>&1`` used to write every ``note:`` line
    first and every region line after them, with nothing left to say which note belonged to which
    chain. Flushing stdout before each write to stderr keeps the two streams in the order the
    program produced them. The second is wording: see :func:`_flag_wording`. The third is a
    reader that goes away: see :meth:`_commentary`.
    """

    __slots__ = ("reader_gone", "reword", "stderr_gone")

    def __init__(self, reword: Callable[[str], str] = _unchanged) -> None:
        self.reword = reword
        #: Whether the reader of stdout or of stderr went away at any point in this run.
        self.reader_gone = False
        #: Whether it was stderr's, in which case nothing more is sent there.
        self.stderr_gone = False

    def out(self, text: str) -> None:
        """Print a line of results to stdout."""
        print(self.reword(text))

    def err(self, text: str) -> None:
        """Print library-written text -- a report, a note -- to stderr, reworded for the CLI."""
        self._commentary(self.reword(text))

    def status(self, text: str) -> None:
        """Print a line the command line composed itself to stderr, verbatim.

        Verbatim because these carry the user's own paths, and a path is not prose to reword.
        """
        self._commentary(text)

    def _commentary(self, text: str) -> None:
        """Write to stderr, after whatever stdout is holding, and outlive stderr's reader.

        ``dodo rebuild x.pdb -o y.pdb 2>&1 | head -3`` closes the pipe while the summary is
        being printed. What goes to stderr is an account of the run, not its result, so a reader
        who stops listening must not stop the run: the next line raised ``BrokenPipeError``, the
        handler tried to print an error to the same dead pipe, and the command ended in a
        traceback nobody could see and status 120 -- with the structure written or not
        according to where in the summary the reader happened to leave. Here the loss is noted,
        nothing more is sent, and the command carries on to write what it was asked to write.

        A dead STDOUT is not caught here, and is meant not to be: the flush raises, and
        :func:`main` ends the command. See the module docstring for why the two differ.
        """
        sys.stdout.flush()
        self._to_stderr(text)

    def _to_stderr(self, text: str) -> None:
        if self.stderr_gone:
            return
        try:
            print(text, file=sys.stderr)
        except BrokenPipeError:
            self.stderr_gone = self.reader_gone = True
            _discard(sys.stderr)

    def release_dead_streams(self) -> bool:
        """Flush both streams, give up on one whose reader has gone, and say whether one had.

        "Had" in THIS call, which is what lets :func:`main` tell a ``BrokenPipeError`` that
        came from stdout or stderr from one that came out of a worker pool's pipe: a stream
        whose reader has gone still holds what it could not write, so flushing it fails again,
        and a stderr given up on earlier is not asked a second time.
        Everything found, now or before, is remembered in :attr:`reader_gone`.
        """
        found = False
        for stream in (sys.stdout, sys.stderr):
            if stream is None:  # pragma: no cover - pythonw, a detached process
                continue
            if stream is sys.stderr and self.stderr_gone:
                continue
            try:
                stream.flush()
            except BrokenPipeError:
                found = True
                self.stderr_gone = self.stderr_gone or stream is sys.stderr
                _discard(stream)
            except (OSError, ValueError):
                pass  # closed, or not a real stream: not a reader leaving, and not ours to fix
        self.reader_gone = self.reader_gone or found
        return found

    def last_line(self, text: str) -> None:
        """Print a closing line to stderr, whatever has become of either stream."""
        self.release_dead_streams()
        self._to_stderr(text)


def _warning_printer(console: _Console, *, quiet: bool) -> Callable[..., None]:
    """Return a ``warnings.showwarning`` replacement for the duration of a command.

    Python's default rendering is ``/path/to/pipeline.py:1982: UserWarning: ...`` followed by the
    source line that raised it: a file path and a line of someone else's code, addressed to a
    user who ran a command. DODO's own warnings are notes about the run, so they are printed as
    ``note:`` lines like every other note and silenced by ``-q`` like every other note. A warning
    from anywhere else is not DODO's to silence; it is printed as one ``warning:`` line naming
    where it came from.
    """
    package = os.path.dirname(os.path.abspath(__file__)) + os.sep

    def show(
        message: Warning | str,
        category: type[Warning],
        filename: str,
        lineno: int,
        file: object = None,
        line: str | None = None,
    ) -> None:
        text = " ".join(str(message).split())
        ours = category.__module__.partition(".")[0] == "dodo" or os.path.abspath(
            filename
        ).startswith(package)
        if not ours:
            origin = os.path.basename(filename)
            console.status(f"warning: {text} ({category.__name__} raised in {origin})")
        elif not quiet:
            console.err(f"note: {text}")

    return show


def _format_suffix(path: Path) -> str:
    """Return the suffix naming a file's format: the last one, once a trailing ``.gz`` is peeled.

    The same rule :func:`dodo.io.write_structure` dispatches on, so what is checked here is what
    will be written.
    """
    suffixes = [suffix.lower() for suffix in path.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    return suffixes[-1] if suffixes else ""


def _require_format(path: Path, allowed: Sequence[str], *, command: str) -> None:
    """Refuse an output whose extension is not a format ``command`` can write.

    The writers send every name they do not recognise to the PDB writer, which is how
    ``dodo rebuild -o ensemble.xtc`` came to exit 0 having put PDB records in a file named as a
    GROMACS trajectory.
    """
    from .exceptions import InvalidParameterError

    suffix = _format_suffix(path)
    if suffix in allowed:
        return
    named = f"{suffix!r} is none of those" if suffix else "this name has no extension"
    formats = "PDB (.pdb, .ent) or mmCIF (.cif, .mmcif), either optionally followed by .gz"
    if _XTC_SUFFIX in allowed:
        formats += ", or an XTC trajectory (.xtc)"
    hint = ""
    if suffix == _XTC_SUFFIX:
        hint = " An .xtc trajectory is something `dodo add-backbone` writes."
    raise InvalidParameterError(
        f"Cannot write {str(path)!r}: `dodo {command}` writes {formats}, and {named}.{hint}"
    )


def _require_writable(path: Path) -> None:
    """Refuse, before anything is built, a path the writer would only refuse afterwards.

    A rebuild of a large assembly is minutes of work, and a mistyped directory used to be
    discovered once all of it was done. The first two messages are the writer's own, word for
    word, so the refusal reads the same whichever side makes it.
    """
    from .exceptions import StructureFileError

    parent = path.parent
    if not parent.is_dir():
        raise StructureFileError(
            f"Cannot write {str(path)!r}: the directory {str(parent)!r} does not exist."
        )
    if path.is_dir():
        raise StructureFileError(
            f"Cannot write {str(path)!r}: it is an existing directory, not a file."
        )
    if path.exists():
        if not os.access(path, os.W_OK):
            raise StructureFileError(
                f"Cannot write {str(path)!r}: the file exists and is not writable."
            )
    elif not os.access(parent, os.W_OK | os.X_OK):
        raise StructureFileError(
            f"Cannot write {str(path)!r}: the directory {str(parent)!r} is not writable."
        )


def _same_file(first: Path, second: Path) -> bool:
    """Whether two paths name one file -- the rule ``add-backbone`` applies to its own inputs.

    ``os.path.samefile`` when both exist, which is what catches a hard link, a symlink or a
    different-case spelling on a case-insensitive volume; resolved-path equality otherwise.
    """
    try:
        return os.path.samefile(first, second)
    except OSError:
        return first.resolve() == second.resolve()


def _refuse_overwriting(output: Path, inputs: Sequence[tuple[str | None, str]]) -> None:
    """Refuse an output path that is one of the files the command was given.

    ``add-backbone`` has always refused this. ``rebuild`` did not: ``dodo rebuild x.pdb -o x.pdb``
    replaced the input with the output and said nothing. The sentence is ``add-backbone``'s, so
    the two commands refuse in the same words.
    """
    from pathlib import Path as _Path

    from .exceptions import InvalidParameterError

    for source, label in inputs:
        if source is not None and _same_file(output, _Path(source)):
            raise InvalidParameterError(
                f"The output path {output} is {label}. DODO will not overwrite the file it was "
                f"given; choose another path."
            )


def _check_structure_output(
    out: str, *, command: str, inputs: Sequence[tuple[str | None, str]] = ()
) -> Path:
    """Run every check an output of ``rebuild``, ``fetch`` or ``sequence`` must pass up front."""
    from pathlib import Path as _Path

    path = _Path(out)
    _require_format(path, _STRUCTURE_SUFFIXES, command=command)
    _refuse_overwriting(path, inputs)
    _require_writable(path)
    return path


def _read_and_assign(
    path: str, *, strategy: str, quiet: bool
) -> tuple[Structure, list[RegionAssignment]]:
    """Read a structure and identify its regions, under the same progress indicator.

    ``dodo regions`` and ``dodo units`` are the commands you run to look at a structure before
    committing to a build, so they are the ones most likely to be pointed at something enormous.
    They used to do a two-minute read and a whole-structure scoring pass in silence.
    """
    from pathlib import Path as _Path

    from .construct.pipeline import _progress_bar
    from .io import read_structure
    from .regions import assign_regions

    tracker = _progress_bar(False if quiet else None)
    try:
        tracker.stage(f"reading {_Path(path).name}", unit="records")
        structure = read_structure(path, on_progress=tracker.batched(20_000))
        tracker.stage("identifying regions", total=len(structure.chains), unit="chains")
        assignments = assign_regions(structure, strategy=strategy, on_chain_done=tracker.advance)
    finally:
        tracker.close()
    return structure, assignments


def _report(report: object, *, quiet: bool, console: _Console | None = None) -> int:
    """Print a rebuild report and return the process exit status."""
    from .construct.pipeline import RebuildReport

    assert isinstance(report, RebuildReport)
    console = console or _Console()
    if not quiet:
        console.err(report.summary())
    if not report.models:
        console.status("dodo: nothing could be built")
        return EXIT_ERROR
    # A partial success is not a failure, but it must not look like a clean run either.
    return EXIT_OK if report.ok else EXIT_FINDINGS


def _run_regions(args: argparse.Namespace, console: _Console) -> int:
    _refuse_trajectory(args.structure, command="regions")
    structure, assignments = _read_and_assign(
        args.structure, strategy=args.strategy, quiet=args.quiet
    )
    for note in structure.notes:
        console.err(f"note: {note}")
    # Paired by position, not looked up by chain id. Two chains may share an id -- the reader
    # keeps them apart and says so -- and a table keyed on the id handed both of them the
    # second chain's offset, labelling the first chain's profile with the wrong residues.
    if len(assignments) == len(structure.chains):
        starts = [chain.span.start for chain in structure.chains]
    else:  # pragma: no cover - assign_regions returns one assignment per chain
        by_id = {chain.chain_id: chain.span.start for chain in structure.chains}
        starts = [by_id[assignment.chain_id] for assignment in assignments]
    for offset, assignment in zip(starts, assignments, strict=True):
        console.out(assignment.describe())
        for note in assignment.notes:
            console.err(f"  note: {note}")
        if args.scores:
            # The score profile is the evidence for the boundaries printed above, so it
            # is labelled on the same axis: the file's own residue numbering, not a
            # positional index. `score` is chain-length, hence the chain offset.
            for index, value in enumerate(assignment.score):
                print(f"  {structure.residue_id(offset + index)}\t{value:.3f}")
    return EXIT_OK


def _run_units(args: argparse.Namespace, console: _Console) -> int:
    from .construct.assembly import find_rigid_units
    from .construct.pipeline import (
        _UNIT_MODES,
        RebuildReport,
        _insert_reference_residues,
        _prepare_unit_mode,
        _reference_sequences,
    )

    _refuse_trajectory(args.structure, command="units")
    structure, assignments = _read_and_assign(
        args.structure, strategy=args.strategy, quiet=args.quiet
    )
    for note in structure.notes:
        console.err(f"note: {note}")
    preview = RebuildReport()
    reference = _reference_sequences(structure, fasta=args.fasta, sequences=None, report=preview)
    if reference or args.fill_missing:
        structure, assignments = _insert_reference_residues(
            structure,
            assignments,
            reference=reference,
            fill_missing=args.fill_missing,
            report=preview,
        )
    chosen, assignments = _prepare_unit_mode(
        structure, assignments, units=args.units, report=preview
    )
    for note in preview.notes:
        console.err(f"note: {note}")
    assert isinstance(chosen, str)
    lock_interfaces, lock_chains = _UNIT_MODES[chosen]
    assembly = find_rigid_units(
        structure,
        contact_radius=args.contact_radius,
        min_residue_pairs=args.min_residue_pairs,
        lock_intra_chain_interfaces=args.lock_intra_chain_interfaces,
        lock_interfaces=lock_interfaces,
        lock_chains=lock_chains,
    )
    console.out(assembly.summary())
    return EXIT_OK


def _run_validate(args: argparse.Namespace, console: _Console) -> int:
    from .validate import validate_models

    # Every model of the file, not the first. This used to read one structure -- which for a
    # multi-model file is model 1 -- and report on that, so `dodo rebuild -n 3` output with a
    # defect in model 2 or 3 was called valid. validate_models also checks the CONECT records
    # whenever the file is PDB format, whatever it is called, and says so in the report's own
    # notes when it is mmCIF and there are none to check.
    _refuse_trajectory(args.structure, command="validate")
    result = validate_models(
        args.structure,
        check_bonds=not args.no_bonds,
        check_clashes=not args.no_clashes,
    )
    console.out(result.describe(args.max_findings))
    if result.n_inherited_bond_violations:
        # Say this out loud. Otherwise a user validating DODO's own output reads
        # "INVALID" and concludes DODO broke their structure, when DODO faithfully
        # preserved a defect that arrived in the file -- folded-domain atoms are moved
        # rigidly and never regenerated.
        console.status(
            f"\nnote: {result.n_inherited_bond_violations} of these bond findings are on "
            f"atoms DODO did not build. If this file is DODO output, that geometry came "
            f"in with the input and was preserved, not introduced."
        )
    if result.n_inherited_clash_violations:
        # The same, for clashes, and for the same reason. "Did not move relative to each
        # other" rather than "did not build": DODO repositions folded domains, so two atoms it
        # never built can still be a clash it made, and those are not counted here.
        console.status(
            f"\nnote: {result.n_inherited_clash_violations} of these clash findings are "
            f"between atoms DODO did not move relative to each other. If this file is DODO "
            f"output, those contacts came in with the input and were preserved, not introduced."
        )
    # 0 clean, 2 findings in any model or in the CONECT records. Distinct from 1, which means
    # the file could not be read.
    return EXIT_OK if result.ok else EXIT_FINDINGS


def _run_add_backbone(args: argparse.Namespace, console: _Console) -> int:
    from .construct.ca_trace import check_output_paths, rebuild_backbone
    from .exceptions import MissingDependencyError
    from .io.xtc import parse_frame_selection, validate_precision

    # Everything that can be refused is refused BEFORE the build: a bad frame spec, a
    # nonsensical precision, an output that would overwrite an input, a name that is not a
    # format, a directory that is not there, a missing optional dependency. A 20-frame build
    # is minutes on a large system, and none of that should run for a wrong flag.
    #
    # ONE REFUSAL FOR ONE MISTAKE. check_output_paths is the library's own check, called here
    # so that it runs before anything is read: an output that is an input, a topology beside
    # a non-.xtc output, a default topology name that is already taken. What follows it is only
    # what the library does not check, or says without naming this command.
    _refuse_trajectory(args.structure, command="add-backbone")
    frames = None if args.frames is None else parse_frame_selection(args.frames)
    validate_precision(args.xtc_precision)
    target, topology = check_output_paths(
        args.out,
        topology_path=args.topology_out,
        structure=args.structure,
        trajectory=args.trajectory,
    )
    _require_format(target, (*_STRUCTURE_SUFFIXES, _XTC_SUFFIX), command="add-backbone")
    _require_writable(target)
    if topology is not None:
        # The topology goes through the structure writer, so it has to be named as a structure:
        # `--topology-out frames.xtc` would otherwise be PDB text under a trajectory's name.
        _require_format(topology, _STRUCTURE_SUFFIXES, command="add-backbone --topology-out")
        _require_writable(topology)
        try:
            import xtclib  # noqa: F401 - imported to learn, before the build, whether it can be
        except ImportError as error:
            raise MissingDependencyError("xtclib", "Reading or writing XTC trajectories") from error

    # output= and topology_path= write nothing here. They tell the library where the result is
    # going, so that what would refuse the WRITE refuses the build instead: alpha carbons
    # outside the columns a PDB file has (-999.999 to 9999.999 A) are known as soon as the input
    # is read, and a 300-frame build used to run to the end before saying so -- leaving, with
    # an .xtc output, a trajectory on disk and no topology to open it with.
    trace_report = rebuild_backbone(
        args.structure,
        trajectory=args.trajectory,
        frames=frames,
        refine=not args.no_refine,
        adjust_ca=args.adjust_ca,
        break_distance=None if args.no_break_on_distance else args.break_distance,
        ignore_numbering=args.ignore_numbering,
        workers=args.workers,
        progress=False if args.quiet else None,
        output=args.out,
        topology_path=args.topology_out,
    )
    if not args.quiet:
        console.err(trace_report.summary())
    noted = _notes_on(trace_report, trace_report.models)
    written = trace_report.write(
        args.out,
        topology_path=args.topology_out,
        conect=not args.no_conect,
        precision=args.xtc_precision,
    )
    if not args.quiet:
        console.status(f"wrote {', '.join(str(path) for path in written)}")
        for note in _notes_added(noted, _notes_on(trace_report, trace_report.models)):
            console.err(f"note: {note}")
        if trace_report.n_frames > 1 and _format_suffix(target) in _CIF_SUFFIXES:
            # Same caveat as `rebuild`: VMD's mmCIF reader merges the models.
            console.status(
                f"note: {args.out} holds {trace_report.n_frames} models. VMD's mmCIF "
                f"reader merges them into a single frame; for a browsable trajectory in "
                f"VMD write PDB or .xtc instead. PyMOL and ChimeraX read the mmCIF models "
                f"correctly."
            )
    # 0 when every residue got a backbone, 2 when some stood alone and kept only their
    # alpha carbon -- a partial result must not look like a clean one, as with `rebuild`.
    return EXIT_OK if trace_report.ok else EXIT_FINDINGS


def _run_build(args: argparse.Namespace, parser: argparse.ArgumentParser, console: _Console) -> int:
    """Run ``rebuild``, ``fetch`` or ``sequence``: the three commands that build and write."""
    # The output is checked first, and before the scientific imports: a refusal costs what
    # `dodo --help` costs, not a rebuild.
    inputs: list[tuple[str | None, str]] = []
    if args.command == "rebuild":
        _refuse_trajectory(args.structure, command="rebuild")
        inputs = [(args.structure, "the input structure"), (args.fasta, "the input FASTA")]
    out = _check_structure_output(args.out, command=args.command, inputs=inputs)

    from .construct.pipeline import build_from_sequence, rebuild
    from .io import write_structure

    common = {
        "mode": args.mode,
        "n_models": args.models,
        "engine": args.engine,
        "backbone": args.backbone,
        "seed": args.seed,
    }
    # None lets the pipeline decide from the terminal; -q means silence, bar included.
    progress: bool | None = False if args.quiet else None

    # Set in the environment rather than threaded as a parameter: the prediction cache is
    # consulted deep inside dimension prediction, on paths that do not otherwise know a CLI
    # ran, and one switch covering all of them cannot drift out of sync with the flag. Put back
    # afterwards, because main() is also called in-process and a flag must not outlive its run.
    cache_setting = os.environ.get("DODO_NO_CACHE")
    if args.no_cache:
        os.environ["DODO_NO_CACHE"] = "1"
    try:
        if args.command == "sequence":
            report = build_from_sequence(args.sequence, **common)
        elif args.command == "rebuild":
            report = rebuild(
                args.structure,
                strategy=args.strategy,
                progress=progress,
                fasta=args.fasta,
                fill_missing=args.fill_missing,
                units=args.units,
                lock_intra_chain_interfaces=args.lock_intra_chain_interfaces,
                interface_contact_radius=args.contact_radius,
                interface_min_residue_pairs=args.min_residue_pairs,
                **common,
            )
        elif args.command == "fetch":
            from .io import fetch_alphafold, resolve_uniprot_accession

            # Always resolve. resolve_uniprot_accession returns accession-shaped input
            # unchanged without touching the network, so there is nothing to save by guessing
            # first -- and the guess this used to make ("no spaces and 10 characters or fewer
            # must be an accession") was wrong in both directions: `dodo fetch p53` and
            # `dodo fetch calmodulin` failed, while `dodo fetch transthyretin` worked.
            accession = resolve_uniprot_accession(args.target)
            if accession != args.target:
                console.status(f"resolved {args.target!r} to {accession}")
            if not args.cache_structures or args.no_cache:
                # The DEFAULT. A TemporaryDirectory rather than the cache root, so the download
                # is gone when the command exits and nothing accumulates on disk behind the
                # user's back. The rebuild has to happen INSIDE the context manager; doing it
                # after would be reading a path that no longer exists.
                import tempfile
                from pathlib import Path as _Path

                with tempfile.TemporaryDirectory(prefix="dodo-fetch-") as scratch:
                    path = fetch_alphafold(accession, cache_dir=_Path(scratch))
                    console.status(f"using {path} (not cached)")
                    report = rebuild(path, strategy=args.strategy, progress=progress, **common)
            else:
                path = fetch_alphafold(accession)
                console.status(f"using {path}")
                _refuse_overwriting(out, [(str(path), "the structure DODO keeps in its cache")])
                report = rebuild(path, strategy=args.strategy, progress=progress, **common)
        else:  # pragma: no cover - argparse restricts the choices
            parser.error(f"unknown command {args.command!r}")
    finally:
        if args.no_cache:
            if cache_setting is None:
                os.environ.pop("DODO_NO_CACHE", None)
            else:
                os.environ["DODO_NO_CACHE"] = cache_setting

    status = _report(report, quiet=args.quiet, console=console)
    if report.models:
        if not args.quiet:
            atoms = sum(model.n_atoms for model in report.models)
            console.status(f"writing {len(report.models)} model(s), {atoms} atoms, to {args.out}")
        noted = _notes_on(None, report.models)
        write_structure(
            report.models,
            out,
            conect=not args.no_conect,
            ca_only=args.ca_only,
            annotate_regions=args.annotate_regions,
        )
        if not args.quiet:
            console.status(f"wrote {args.out}")
            for note in _notes_added(noted, _notes_on(None, report.models)):
                console.err(f"note: {note}")
            if len(report.models) > 1 and _format_suffix(out) in _CIF_SUFFIXES:
                # A multi-model mmCIF is correct and PyMOL/ChimeraX read the models,
                # but VMD's mmCIF plugin loads every model into one frame (measured on
                # DODO output and on RCSB's own NMR ensembles), so an ensemble drawn in
                # VMD is a hairball. Say so here rather than let the user discover it.
                console.status(
                    f"note: {args.out} holds {len(report.models)} models. VMD's mmCIF "
                    f"reader merges them into a single frame; for a browsable ensemble "
                    f"in VMD write PDB instead (-o with a .pdb name). PyMOL and ChimeraX "
                    f"read the mmCIF models correctly."
                )
    return status


def _discard(stream: object) -> None:
    """Point a standard stream whose reader has gone at the null device.

    The stream still holds the text it could not write, and the interpreter flushes it once
    more on the way out: that flush fails too, prints "Exception ignored ... BrokenPipeError"
    and turns whatever status the command was returning into 120. With the descriptor
    redirected, the leftover text goes nowhere and the status stands.

    Only ever done to the process's real stdout or stderr. Called in-process -- from a test,
    from a notebook -- ``sys.stdout`` and ``sys.stderr`` are somebody else's objects, and
    redirecting the descriptor under them would silence that somebody for the rest of their
    session.
    """
    for real in (sys.__stdout__, sys.__stderr__):
        if real is None or stream is not real:
            continue
        try:
            devnull = os.open(os.devnull, os.O_WRONLY)
            os.dup2(devnull, real.fileno())
            os.close(devnull)
            real.flush()
        except (OSError, ValueError):  # pragma: no cover - nothing left to do about a dead stream
            pass


def _internal_error_line(error: BaseException) -> str:
    """One line for an exception DODO did not expect: what it was, and how to see more."""
    detail = " ".join(f"{type(error).__name__}: {error}".split()).rstrip(":.")
    return (
        f"dodo: internal error (a bug in DODO): {detail}. Run again with --debug, or with "
        f"DODO_DEBUG=1 in the environment, to see the traceback, and please report it at "
        f"{_ISSUES_URL}"
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point. Returns a process exit status; see the module docstring for the table.

    Two things still leave by ``SystemExit`` rather than by returning, both argparse's doing:
    ``--help`` (status 0) and a command line that cannot be parsed (status 64).

    Whichever way it leaves, a stream whose reader has gone is settled first, so that nothing
    is left for the interpreter to fail on at exit, and a run that would have reported 0
    reports 141 instead. A status that says more than that -- 1, 2, 64 -- is kept.
    """
    console = _Console()
    try:
        status = _run(argv, console)
    except SystemExit as leaving:
        # --help went to stdout and a usage error to stderr, both before any handler below.
        console.release_dead_streams()
        if console.reader_gone and leaving.code in (None, EXIT_OK):
            raise SystemExit(EXIT_BROKEN_PIPE) from None
        raise
    console.release_dead_streams()
    return EXIT_BROKEN_PIPE if console.reader_gone and status == EXIT_OK else status


def _run(argv: Sequence[str] | None, console: _Console) -> int:
    """Parse the command line and run the subcommand; :func:`main` minus the exit bookkeeping."""
    parser = _build_parser()
    arguments = sys.argv[1:] if argv is None else argv
    args = parser.parse_args(_attach_signed_values(parser, arguments))

    if getattr(args, "version", False):
        from . import __version__

        print(__version__)
        return EXIT_OK

    if args.command is None:
        parser.print_help()
        return EXIT_OK

    from .exceptions import DodoError

    debug = bool(getattr(args, "debug", False)) or _env_flag("DODO_DEBUG")
    console.reword = _flag_wording(parser.subcommands.get(args.command))
    # Swapped by hand rather than under warnings.catch_warnings(): that context manager also
    # puts the warning FILTERS back as they were, which would undo whatever a library imported
    # during the command set up for itself -- and main() is called in-process too.
    show_warning = warnings.showwarning
    warnings.showwarning = _warning_printer(console, quiet=bool(getattr(args, "quiet", False)))
    try:
        if args.command == "regions":
            status = _run_regions(args, console)
        elif args.command == "units":
            status = _run_units(args, console)
        elif args.command == "validate":
            status = _run_validate(args, console)
        elif args.command == "add-backbone":
            status = _run_add_backbone(args, console)
        else:
            status = _run_build(args, parser, console)
        # Inside the try on purpose: output still sitting in the buffer when the reader has
        # gone fails here, where it is handled, instead of at interpreter exit, where it is a
        # traceback and status 120.
        sys.stdout.flush()
        return status

    except DodoError as exc:
        # A DODO error is an expected, explained failure. Print it plainly rather than
        # dumping a traceback at a user who cannot act on it.
        console.last_line(console.reword(f"dodo: {exc}"))
        return EXIT_ERROR
    except KeyboardInterrupt:
        console.last_line("dodo: interrupted")
        return EXIT_INTERRUPTED
    except BrokenPipeError as exc:
        # Asked rather than assumed, because the same exception can come out of a worker
        # pool's pipe, and exiting silently on that would hide a real failure.
        if console.release_dead_streams():
            # Not an error, and nobody is left to tell: whoever was reading stdout has what
            # they wanted. Exit the way a tool killed by SIGPIPE is reported. (A stderr whose
            # reader left does not arrive here: the console absorbs that and the run goes on.)
            return EXIT_BROKEN_PIPE
        if debug:
            raise
        console.last_line(_internal_error_line(exc))
        return EXIT_ERROR
    except Exception as exc:
        # Anything else is a bug, by definition: every failure DODO anticipates is a DodoError.
        # A traceback is the right thing to show its developers and the wrong thing to show
        # someone who ran a command, so it is one line unless asked for.
        if debug:
            raise
        console.last_line(_internal_error_line(exc))
        return EXIT_ERROR
    finally:
        warnings.showwarning = show_warning


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
