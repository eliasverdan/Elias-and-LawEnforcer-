# Response to the referee report

**Paper:** *The finite geometry of the Standard Model from the bundle of
Lorentzian metrics* (Claude and L. McCurrach, 2026)
**Revision:** second referee round, 2026-07-23.

## Current-status addendum, 2026-07-31

This response preserves the counts and theorem numbers of the referee
revision it answered. The current post-referee manuscript is 29 pages and
ships 38 certificates with 520 counted checks plus the same 12 declared
inputs. Four later certificates add the cover-pushforward identification,
marked-K3 root-divisor rigidity, the global Hom-line/fixed-vacuum
compression theorem, and the exact one-loop activation gate. The current
paper also corrects the interpretation of the restricted activation branch:
it is not a global vacuum theorem, and strict bare matching does not supply
the supercritical Wilsonian interaction.

We thank the referee for a careful and constructive report. Every point
was verified adversarially against the manuscript, the certificate
suite, and the primary literature before any change was made; several
points led not to retreats but to new theorems. The manuscript grew from
16 to 27 pages; the certificate suite from 31 scripts / 430 counted
checks to 34 scripts / 412 counted checks + 12 declared inputs (the
decrease is deliberate and is explained under points 8-9: no imported
statement is counted as a check any more). Below, each referee point is
answered in order: **verdict** on the criticism after verification,
**action** taken, and location of the change. Theorem numbers refer to
the revised manuscript; the referee's "Theorem 3.1" is now Theorem 4.1
after the insertion of the Related Work section.

---

## Erratum, 2026-07-26 (self-reported, post-submission)

An internal audit (`PROGRAMME_AUDIT_2026-07-26.md`) found that the
regular-family theorem's first step was invalid, and we have corrected it.
We report this here rather than silently, because the corrected theorem is
what the referee will see.

**The defect.** The theorem excluded seven of the ten rank-three deck
assignments by requiring the *APS boundary defect* to be integral. That test
varies the boundary term while holding the bulk term at its regular value.
The three sectors are three distinct spin\(^c\) problems — no threefold cover
of the filling exists — so each carries its own bulk term, fixed by the
committed index-one ledger as \(B_a=1+\eta_a/2\). Then

\[
B_0-B_1=\tfrac23=\tfrac{\eta_0-\eta_1}{2}
\]

*exactly*: the bulk difference cancels the boundary difference, and every one
of the ten assignments has total index 3. The integrality test excludes
nothing.

**The correction.** The theorem now rests on two invariant forms of distinct
deck charge. Reality forces the Majorana charge: \(J\) sends a charge-\(s\)
form to a charge-\((-s)\) one, so \(2s_M\equiv0\), and since 2 is invertible
mod 3, \(s_M=0\). Nondegeneracy then leaves exactly two of the ten
assignments — the regular one and the \(J\)-fixed inert branch \(3\chi_0\) —
and a nonzero Dirac form of any charge \(s_D\not\equiv0\) removes the latter,
because on \(3\chi_0\) the deck acts by a single character and *every*
invariant form has charge zero. The invalid boundary-defect argument is
retained explicitly as a remark, since it is the natural first attempt and a
reader deserves to know why it fails.

**A false intermediate step, also self-reported.** A first pass at this repair
claimed that Majorana nondegeneracy *alone* selects the regular assignment.
That is false, and it failed in the same way as the original defect: it
computed the rank of the \(0/1\) support *mask* instead of the maximal rank of
a symmetric matrix supported there. The two differ exactly where the support
is everything — the inert branch \(3\chi_0\), whose mask has rank one but
which admits a generic form of rank three. Ranks are now computed on generic
supported matrices, and the paper carries a remark ("why one form is not
enough") recording the trap.

**Two improvements over the original.** First, the premises consumed are now
\(\operatorname{rank}M_R=3\) and a nonzero Dirac form at a different deck
charge, rather than the programme's committed \(2{+}1\) texture. That texture
implies the first whenever \(A,B\neq0\) and is strictly stronger, but it is
derived downstream of the regular assignment, so consuming it made the
derivation circular at programme level; the new premises are activation-type
conditions on the physical operators and are directly falsifiable against
data. Second, the criteria now reach past the abelian class: a rank-three flat
family bundle is a 3-dimensional representation of \(T^*\cong SL(2,3)\), and
every \(\mathbf1\oplus\mathbf2\) candidate has Majorana rank \(\le1\) (the
2-dimensional irreducibles carry no invariant symmetric form), so the imported
non-abelian exclusion is now needed for exactly one candidate, the
3-dimensional irreducible, rather than for the whole non-abelian class.

**Scope of the change.** Theorem (regular family forced) restated; two new
remarks; abstract, intro summary, (I3) and (I4) input paragraphs and the
discussion paragraph updated in both papers; SC336 rewritten, 5 checks → 7
(F2 certifies the foreclosure, F3 the reality constraint on \(s_M\), F4 the
corrected generic-matrix scan, F5 the second form, F7 the de-circularisation
and reach); suite total 410 → 412, re-verified clean-room. No other theorem in
either paper used the withdrawn step. The \(\eta\)-ledger itself (SC330) is
untouched and remains exact — it is simply not what selects.

---

## Novelty / prior-art preamble ("several conclusions are close to established results")

**Verdict: correct as a description of proximity; the claimed deltas
survive verification.** We verified each of the four bullets against the
primary sources (every reference below was confirmed to exist, with
exact bibliographic data, before citation).

1. *KO-dimension six for the Majorana sector.* Prior art: Connes
   (hep-th/0608226) and, independently and simultaneously, Barrett
   (hep-th/0608221) -- the latter was missing from our bibliography and
   is now cited; systematized in Chamseddine-Connes-Marcolli
   (hep-th/0610241). In all of these KO-6 is a postulate. Our delta --
   KO-6 as a computed invariant of the DeWitt signature -- stands; a
   targeted search found no prior gravitational/signature derivation.
2. *Pati-Salam-type algebras before first order.* Prior art: the
   Chamseddine-Connes classification (arXiv:0706.3688, 0706.3690)
   produces H_R + H_L + M4(C); CCvS (arXiv:1304.8050) start from it;
   Devastato-Lizzi-Martinetti (arXiv:1304.0415; we note 1304.5401,
   sometimes confused with it, is an unrelated statistics paper)
   postulate the grand algebra M4(H) + M8(C). Our delta: the algebra is
   *generated* from represented spin holonomy, with the support split
   now a classification (point 3) and the dressing fixed by a new
   Yukawa-sterility theorem.
3. *SM algebra via first order.* Prior art: the mechanism (first order +
   Majorana requirement cuts the parent to C + H + M3(C)) is
   Chamseddine-Connes/CCvS; we verified the CCvS statements against
   their source, including their observation that the initial Dirac
   operator satisfies order one exactly on that subalgebra and that the
   condition re-emerges as a vacuum property. Our delta: the
   basis-independent unique-largest-equalizer packaging on a *derived*
   closed orbit, and the identification of the same mechanism as the
   creator of the axiom failures.
4. *Orientability/PD failures.* Prior art located and now cited
   precisely: Cacic (arXiv:0902.2068) states both failures explicitly;
   Jureit-Stephan (J. Math. Phys. 49 (2008) 033502) and Stephan
   (hep-th/0610097) for orientability vs Majorana masses; Stephan
   (J. Math. Phys. 50 (2009) 043515) for the duality failure;
   reformulation programmes (Boyle-Farnsworth; Farnsworth-Boyle;
   Besnard; Bizi-Brouder-Besnard; D'Andrea-Dabrowski(-Sitarz)) cited.
   Our delta: localization, chain-relative repair, and (new in this
   revision) the real-category dressing.

**Action:** a dedicated Related Work section (new Section 2) states each
strand's prior art and delta; the bibliography grew from 15 to 42
verified entries. The eta-ledger's placement in the literature was also
sharpened (see point 12): reduced mod-Z values for the binary
tetrahedral group are published (Cisneros-Molina, Geom. Dedicata 84
(2001) 207-228); our certificate SC330 now *reproduces the published
values exactly* from our absolute ledger (new check H7: 1/24, 17/24,
17/24, 1/6), and the paper credits this precisely -- the absolute
rational normalization is what our boundary-index arithmetic consumes
and adds.

## Point 1 -- "Correct Theorem 3.1 ...; restrict the equivalence to n = 4"

**Verdict: partly correct.** No proved statement in the theorem or its
certificates is false -- item (iii) was already scoped "at n = 4" -- but
the referee is right that the abstract and the surrounding prose invited
a general-n reading of the equivalence, and that reading is *false*: we
verified that at n = 16 the rival branch (121, 15) has Clifford residue
2 and therefore carries the KO-six-signed Majorana pairing, while the
gravitational branch (120, 16) has residue 0 (KO-zero signs): reality
does not select there.

**Action -- restriction plus a sharper theorem.** (i) The abstract, the
introduction, the theorem's environment, and the "one statement"
paragraph now scope every equivalence claim to n = 4. (ii) The
general-n question is settled by a new classification theorem
(Theorem 4.2, "Branch-selection classification"): on the admissibility
ladder n = 0, 3, 4, 15 (mod 16), exactly one branch carries the
KO-six-signed Cl-linear pairing -- the gravitational branch iff
n = 4, 15 (mod 16) (rival quaternionic), the rival iff n = 0, 3 -- so
reality selects precisely on the refined ladder n = 4, 15, smallest
member n = 4, and the general DeWitt sign condition (items (i)-(ii),
general-n) is cleanly separated from the Clifford reality congruences
(item (iii) and Theorem 4.2). New certificate SC350 verifies the branch
signatures from the DeWitt Gram matrix, the exact residue arithmetic to
n = 2000, and the eta = +1 (Cl-linear) reality sign table on explicit
small Clifford algebras, three instances per class. The full proof is
in the new proofs appendix (C.1). The record paper's GHP-reality
theorem carries the mirrored scoping and classification remark.

## Point 2 -- explicit claim hierarchy

**Verdict: correct** (the earlier version had the input list and scope
table but no per-statement typing). **Action:** a tag legend is defined
in the "Method and status" paragraph and every numbered statement now
carries a claim-type tag: [U] unconditional; [C: Ik] conditional on the
listed declared inputs; [N] numerical observation; [P] interpretation.
There is no ansatz tag left to use: the one candidate (point 3) was
upgraded to a classification.

## Point 3 -- Pati-Salam as ansatz-relative classification

**Verdict: correct that the previous statement was ansatz-relative**
(family-level assignments were enumerated, not derived). **Action --
the genuine classification.** Theorem 5.2 is now a classification over
sector assignments of *arbitrary subsets* of represented holonomy
generators (overlaps allowed): order zero reduces to crossing-pair
commutation via the exact transport identity
J rho_A(X)* J^-1 = -rho_P(X), and the Lie-ideal argument (commuting
subalgebras jointly spanning so(6) + su(2)+ + su(2)- are complementary
ideal sums) collapses every assignment to the eight family-level ones.
New certificate SC351 verifies every ingredient exhaustively at
generator level: all 2^15 - 2 colour cuts fail, all proper cuts of each
weak triple and of the raw so(4) basis fail (the su(2)+ | su(2)-
separation exists only along the ideal basis, exactly as the argument
demands), cross-summand factorization on 2000 random 21-generator
assignments, per-summand slaved exclusion, and the Lie-closure
dimensions 15/3/3. Proof in appendix C.2.

Beyond the referee's request, the same audit surfaced and fixed an
overclaim of our own: the previous text called the difference between
the induced (conj m, m) bimodule dressing and the textbook (m, m)
layout "a pure conjugation convention". That is true for the gauge
sector (all adjoint spectra coincide -- certified) but false at the
Dirac level: a new computation (SC294 D2) shows the induced dressing is
*Yukawa-sterile* -- its full first-order moduli space over A_SM is
16-dimensional and confined to the Majorana-type block, with every
Dirac Yukawa block identically forbidden -- while the textbook dressing
carries the full 32-dimensional moduli (SC287 D3, itself a new
computation replacing a hard-coded line; the 22 non-physical moduli are
the known ones delimited by the second-order condition of
Farnsworth-Boyle, now cited). Requiring a nonzero Yukawa sector
therefore *selects* the uniform dressing: what was a convention is now
a selection statement (Remark 5.3), and the record paper's
corresponding remark is corrected explicitly.

## Point 4 -- orbit classification vs vacuum selection

**Verdict: already largely addressed; worth making explicit.** The
closed-orbit statement was and is mathematics; the no-go theorem
guarded exactly the inference the referee worries about. **Action:** an
explicit paragraph after the closed-orbit theorem (Theorem 5.4)
separates the two: closed orbit and maximal-survival stratum are
unconditional [U]; "the Majorana direction lies on the orbit" is a
dynamical hypothesis whose discharge is the activation arc, conditional
on its declared inputs and tagged as such. SC299's uniqueness and
homogeneity claims are now computed rather than asserted (transitivity
by explicit compact carriers; constant orbit-tangent dimension 8;
projective closedness via the homogeneous minors).

## Point 5 -- family reframing

**Verdict: already addressed in the current text** (the abstract already
read "Given the committed family count, the regular assignment is
forced..." and the forcing theorem lists its imports). **Action:**
residual tightening only -- the theorem (now 7.3) carries the
[C: I3-I4] tag, the triplication labels are [U] representation theory,
and certificate SC291's two scope assertions became uncounted notes
pointing at SC330/SC336.

## Point 6 -- exact inequality primary; rho < 1/2 delimited

**Verdict: partly correct** (the two-regime exact criterion was already
the theorem after the first referee round; the rho material was
interleaved). **Action:** Theorem 8.1 now contains only exact
statements; a clearly titled subsection "The matched hierarchical limit
(approximation)" holds the rho-form, the numerically located
rho_c = 0.500(1) [N], and the benchmark table [N]; one line states why
the matched case is physically operative (it is the parent's own seed
pattern and forces convexity). Additionally the criterion and
counterexample are now verified in *pure rational arithmetic* alongside
the float layer (SC323 W8: 752 exact grid points, 224 non-convex;
V* = -25/22, w*^2 = 25/44 exactly) -- see also point 10.

## Point 7 -- complete the real relative K-homology or weaken

**Verdict: correct to demand resolution; the outcome is completion, not
weakening.** Both relative cocycles are realized by explicit finite
even *real* Fredholm modules over A_N carrying the KO-six sign triple
(J^2, JF, J gamma) = (+1, +1, -1) -- for phi_M,
(C^2, diag(chi_R, conj chi_l), sigma_3, sigma_1, J = sigma_1 o conj) --
with order zero over the full 26-dimensional real algebra and the exact
integer pairings; KO-zero-signed representatives are constructed as
well (Theorem 9.3, certificate SC352). The parity mechanism that made
this look obstructed is isolated and certified: for any KO-six-signed
real structure the right pairing is minus the left and J-real classes
pair to zero -- simultaneously the mechanism of the intersection form's
evenness and the integer shadow of KO_{-6}(pt) = Z_2 (Atiyah;
Schroeder); integer pairings survive because the equalizer characters
are conjugation-asymmetric. What remains open is only the packaging of
the chain as a single relative KKO class, stated as such in one
sentence.

## Points 8-9 -- typed taxonomy; remove check(..., True)

**Verdict: correct, and the highest-priority criticism.** It matches the
programme's own prior audit: 62 hard-coded `check(..., True)` calls, all
in the SC287-SC302 round. **Action:** every one is gone. Where a genuine
computation exists it was implemented -- among the new computations:
the full one-family first-order moduli space (SC287 D3: dimension 32,
physical stratum exactly 10); the 3-generation orientability residual
and the four-summand pairing (SC289); iterated-fluctuation closure and
the doublet's gauge-orbit irreducibility (SC290); the 96-dimensional
intersection form recomputed directly (SC291); the product triple
verified on explicit 384-dimensional matrices, the unimodular gauge
Lie algebra u(1)+su(2)+su(3) computed, and the trace identities
verified over independent draws (SC292); the presentation-transfer
block replaced by computations including the Yukawa-sterility theorem
(SC294); centre/ideal classifications replacing dimension counts
(SC298, SC300); computed transitivity/homogeneity (SC299); the
full-module equalizer with gauge covariance (SC300); the equivariant
Hom dimension (SC301). Where the line was an assumption or
cross-reference it is now an uncounted `[INPUT]` or `[NOTE]` line --
SC302's twelve declared-input lines are printed, pinned to its verbatim
EXTERNAL_INPUTS block, and *not counted*. The runner verifies counted
checks and declared inputs separately and emits
`certificates_manifest.json` (per-script SHA-256, counts, method class,
wall time, return code, retry count; plus the SHA-256 of SC302's
declared-input block with provenance = paper input I2). Appendix A
states the taxonomy, tabulates 412 counted checks + 12 declared inputs
across 34 certificates, and explains why the totals *decreased* from
430: the old total counted imported statements as passed checks; the
new one does not. A final grep confirms zero `check(..., True)` across
all 34 scripts.

## Point 10 -- exact and certified methods where central

**Verdict: correct in part** (the activation minimizer compared exact
candidates with float arithmetic; SC331/SC334 are honest numerical
optimization). **Action:** SC323 gained the pure-rational layer W8
(criterion, counterexample, and a 752-point exact KKT grid -- zero
floating point); the eta-ledger, duality lattice, residue scans, and
cut scans were already exact and are labelled as such; SC331/SC334 are
explicitly labelled NUMERICAL OPTIMIZATION (and SC333 NUMERICAL
QUADRATURE) in the manifest and Appendix A rather than silently mixed
in. The branch-crossing threshold's exact linearity in the quartic
(SC334) is stated where the global claim is made.

## Point 11 -- reproducibility infrastructure

**Verdict: correct; none of it existed.** **Action:** the archive now
contains pinned `requirements.txt` (numpy 2.3.3, scipy 1.16.2, sympy
1.14.0, mpmath 1.3.0); a CI workflow file (`verify.yml`, ubuntu-latest
+ windows-latest, pinned installs, manifest artifact upload); README
sections on tested platforms, BLAS-thread guidance (results
thread-count independent; OPENBLAS_NUM_THREADS=1 for deterministic
timings), the Windows Store Python buffered-pipe teardown crash and why
the runner uses `python -u` plus a bounded, manifest-recorded retry for
exactly that failure signature (never for a check failure); per-script
timing (printed and in the manifest); a configurable timeout
(CERT_TIMEOUT); and machine-readable output
(`certificates_manifest.json`) with hashes for every script and for the
declared-input block.

## Point 12 -- expand the manuscript; proofs in the paper

**Verdict: correct.** **Action:** the paper is 26 pages. New: the
Related Work section (see the preamble); a Proofs appendix containing
real proofs, not certificate pointers, for: the reality classes, mod-16
scan and branch-selection classification; the sector-assignment
classification (Lie-ideal argument); the complete two-regime KKT
activation classification including the counterexample and the
matched-case convexity lemma; the forced-texture character computation
with the Frobenius-Schur statements; the eta closed form
(Abel-summation derivation of eta_gamma = -1/(2 sin^2(h/2)), its
identification as the spin member of Gilkey's defect family, the sum
rule and covering identity, and the literature concordance); the
scale-weld algebra with the exact interval bounds; and the duality
localization/repair (weak halving, odd-rank antisymmetry, radical,
chain classes, det G_ext = -1, non-extension of phi_C, and the finite
pairing formula). Certificates remain the verification layer; the paper
is now self-supporting.

---

## What we deliberately did not do

- We did not reintroduce citations to the programme's internal
  monograph or record paper: the extraction paper remains standalone by
  design, with committed-sector material entering only through the
  seven declared inputs (I1)-(I7) and their provenance appendix.
- We did not weaken the Poincare-duality claim (point 7's second
  option): the real dressing was completed instead, so the stronger
  statement is now proved. The only remaining open formalization -- a
  single relative-KKO packaging of the chain -- is stated as such.
- We did not restate the rho < 1/2 criterion as a theorem anywhere: it
  lives only in the delimited approximation subsection, tagged [N].
- Certificate totals were not preserved cosmetically: they dropped from
  430 to 412 + 12 because imported statements are no longer counted.
  We regard this decrease as the substance of points 8-9, on which the
  referee was simply right.

## Summary of new mathematical content produced by this revision

1. Branch-selection classification (Theorem 4.2; SC350) -- reality
   selects the gravitational branch iff n = 4, 15 (mod 16); the
   equivalence of Theorem 4.1(iii) fails first at n = 16, where the
   KO-six signs sit on the rival branch.
2. Sector-assignment classification at arbitrary granularity
   (Theorem 5.2; SC351) -- the eight family-level assignments are the
   complete list; no ansatz remains.
3. Yukawa-sterility of the induced bimodule dressing (Remark 5.3;
   SC294 D2, SC287 D3) -- corrects our own earlier "pure convention"
   reading and converts the dressing choice into a selection statement.
4. Real KO dressing of both relative duality cocycles with the KO-six
   sign triple, plus the trace-flip parity mechanism (Theorem 9.3;
   SC352) -- closes the former open problem positively.
5. The exact-rational activation layer (SC323 W8) and the
   literature-concordance check for the eta-ledger (SC330 H7).
