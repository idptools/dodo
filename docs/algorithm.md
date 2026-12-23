# How DODO works

Seven steps. The order is not incidental — it *is* the algorithm.

1. **Identify** folded domains, IDRs, and loops, using the all-atom density metric. A *loop* is a
   disordered stretch tethered at both ends inside a **single** connected folded domain, which
   makes it a different problem from an IDR joining two domains.
2. **Predict** each IDR's end-to-end distance from its sequence with ALBATROSS. Loops get no
   prediction — see below.
3. **Reposition the folded domains.** Translate and rotate each one as a rigid body so that
   consecutive domains sit at the predicted end-to-end distance of the IDR between them.
4. **Rebuild loops.**
5. **Rebuild connecting IDRs** between folded domains.
6. **Rebuild terminal IDRs.**
7. **Place the backbone.** N, C and O are added to the rebuilt regions by default;
   `--no-backbone` leaves them alpha-carbon only. Side chains are not built. See {doc}`guide`.

## Why folded domains are never rebuilt

DODO does not regenerate a single folded-domain atom. It only translates and rotates them, as
rigid bodies. Whatever AlphaFold produced — side-chain positions, bond lengths, the lot — comes
through exactly, to the last decimal place.

This has a consequence worth stating plainly: **DODO faithfully preserves defects in its input.**
AlphaFold ships genuinely broken residues; one of the structures in DODO's own test corpus contains
92 pairs of atoms closer together than the shortest bond in any protein, one of them at 0.046 Å.
DODO does not repair those and does not claim to. The validation suite therefore distinguishes
geometry DODO *generated* from geometry it *inherited* — see {doc}`validation`.

## Why step 3 is the one that matters

This is the step that is easy to miss, and an earlier version of the v2 rewrite missed it entirely.

AlphaFold has no way to know how far apart two domains should sit when a disordered linker joins
them, so it packs them far closer than the linker's sequence implies. Measured on the five
connecting linkers of dnmt3a, arf19 and p300, **2.0–5.9× closer**. On p300, a 151-residue linker
connects domains sitting 26.1 Å apart, where the predicted end-to-end distance for that sequence
is 94.9 Å.

Skip step 3 and the linker gets built into a 26 Å gap. The result is a compact blob wedged between
two domains — which is not what the sequence says, and is arguably worse than the spaghetti it
replaced, because it looks deliberate.

Domains are placed by orienting each toward the next, perturbing the orientation, and rejecting
arrangements that clash. Internal geometry is verified to survive the motion: `verify_rigid` asserts
each atom's distance to the domain centroid is unchanged to within 1e-6 Å, and the measured drift is
around 1e-13 Å — floating-point noise rather than deformation.

What moves is a **rigid unit**, not always a single domain. In a complex, folded domains that pack
against each other across chains are grouped and move together or not at all, and for an
experimental structure nothing that arrived with coordinates moves. A single chain with nothing
holding its domains together is the case described above. See {doc}`guide`.

## Why loops get no dimension prediction

A loop's ends are pinned to two anchors inside one folded domain, and that domain is not DODO's to
move. The distance is therefore already decided by geometry. Predicting an end-to-end distance for
it and then failing to achieve it would be inventing a constraint that the structure has already
settled.

Connecting IDRs are different: their anchors belong to two *different* domains, and step 3 has
already moved those domains to the predicted separation.

## Why the build order is loops, then connecting, then terminal

Decreasing order of constraint.

- A **loop** is pinned at both ends inside one domain that cannot move. Least freedom.
- A **connecting IDR** is pinned at both ends, but between two domains that were positioned *for
  it* in step 3.
- A **terminal IDR** is free at one end and can go almost anywhere. Most freedom.

Build the loose regions first and they occupy space the tight ones then cannot avoid. Building in
residue order instead — which an earlier version did — lets a floppy terminal tail wander through
the space a loop needs.

## Region identification

The default is DODO's original **all-atom density** metric: all-atom pairs within 8 Å, per residue,
thresholded at 480. This is the method the package was built and validated on; the author reports it
draws better boundaries than sequence-based disorder predictors, though that comparison predates this
repository and is not benchmarked here. It is reimplemented over a KD-tree rather than
changed — same numbers, 10.1 s down to 7 ms on a 1,086-residue model.

Alternatives, selectable with `-s` / `strategy=`:

`density`
: The default and the validated method. Needs side chains to count.

`contact`
: A CA-only burial score. Composition-free and invariant to whether side chains are modelled,
  which the density score is not. Not the validated method; useful for comparison and for CA-only
  input.

`plddt`
: AlphaFold's own per-residue confidence, from the B-factor column. An explicit opt-in — density
  is DODO's validated default.

`auto`
: `density` for all-atom input, `contact` for input with no side chains, where a pair count cannot
  be compared against the tuned threshold. The choice is made chain by chain, and it reports
  whenever it chose `contact`. It deliberately never picks `plddt`.

`preset`
: Identify nothing; build the regions already attached to the structure. See {doc}`guide`.

Every assignment keeps its score profile and threshold, so a boundary you disagree with can be
audited rather than just re-run with different numbers. Scores are smoothed within a chain, never
across the boundary between two chains.

## What the disordered regions are built with

A self-avoiding growth walk, angle-constrained. Consecutive alpha carbons are placed 3.81 Å apart,
and the CA–CA–CA pseudo-angle is held inside a 91–161° window measured from real structures.

Candidate positions are ordered ideal-first and rejected if they come within 3.20 Å of anything
already placed. There is no relaxation of that threshold: an earlier version dropped it as far as
2.00 Å when no candidate fitted, on the theory that a tight contact beats a failed region. Measured
across three structures at four seeds, that ladder caused 69 of 79 steric clashes and prevented
zero region failures, so it was deleted. If a region genuinely cannot be built at 3.20 Å, DODO
reports the failure and leaves the input coordinates alone.

3.20 Å is itself a limit worth knowing. It is the closest two non-neighbouring alpha carbons may
come, and two alpha carbons that close can carry backbone atoms closer together than real
structures show; most of the steric clashes left in a fresh rebuild come from it. The walk also
knows nothing about the sequence beyond its length: there is no proline-specific geometry and no
cis peptide.

**The ends are placed, not sampled.** Where a region meets a folded domain, the folded residue's
own backbone atoms dictate where the neighbouring rebuilt residue goes — exactly, after a folded
residue; on a small circle, before one — so those residues are pinned there and the walk builds
what lies between. A region with both ends fixed has to *close*: its last free residues must
arrive at the far pin with the right bond length and angle. Each candidate position is therefore
weighted by the probability that a free chain continuing from it lands on the far anchor in
exactly the bonds that are left (the tables ship with `dodo.engines.closure`). The schedule this
replaced got the chain there with a sharp kink at the closing residue. Measured over the 96 loops
and connecting IDRs of dnmt3a, arf19 and p300 at seeds 0–11, the pseudo-angle at the three
residues before the far pin averages 125.8°, 131.6° and 126.8°, against 125.6° mid-chain.

Each model in a multi-model run draws its own target from the physical distribution
P(R) ∝ R²exp(−3R²/2⟨R²⟩), so an ensemble genuinely varies in size. Folded domains are positioned
once and held fixed across every model, so a viewer flicking between frames sees only the
disordered regions move.

## What comes next

Shipped, and where the effort has gone: the alpha-carbon approach itself, and backbone building
(N, C, O) for rebuilt regions — on by default, held out against all-atom simulation at N 0.13 Å,
C 0.17 Å, O 0.48 Å, with every bond length inside a region exact. The peptide-plane lookup is keyed
on five consecutive alpha carbons, worth 2.0% on C and 2.1% on N over the four-carbon form.
The first and last residue of a rebuilt region are pinned where the folded domain's own atoms
put them, so the seam peptides are planar and trans without moving the folded domain.
`--no-backbone` returns alpha-carbon-only output from the same trace. The same backbone step runs
on its own, on any alpha-carbon model or trajectory, as `dodo add-backbone`.

Still ahead, in priority order:

1. Full all-atom reconstruction — side chains, which DODO does not build today.
2. STARLING-generated ensembles as an engine option.
