# Round 7 — the family argument on one premise

**Date:** 2026-07-26
**Certificates:** `verify_round7.py` 10/10, `verify_b_convention.py` 6/6,
`verify_majorana_and_cover.py` 14/14
**Update (same day, §§10–12):** the single premise \(P^{\rm cov}_{\rm GNS}\) below is
itself *derivable*; the B-convention binary is closed (unfavourably, but harmlessly);
and one intermediate claim of this round was wrong and is corrected in §12.
**Follows:** `PROGRAMME_AUDIT_2026-07-26.md` §2.2 (Tier-1 item 4), `proof_round6/COVER_KERNEL_REASSESSMENT.md` §1–2, `proof_round5/FOUR_OBLIGATIONS_SYNTHESIS.md` §1, §5, §7.

---

## Verdict

On the homogeneous branch \(X\simeq\mathbb R\times M\), \(M=S^3/T^*\), the family
architecture reduces to **one** premise:

\[
\boxed{
\begin{aligned}
P^{\rm cov}_{\rm GNS}:\quad
&\text{the physical family coefficient is the minimal deck-covariant}\\
&\text{pointed GNS/Morita module of the canonical finite cover}\\
&p:S^3/Q_8\longrightarrow S^3/T^*,\ \text{with }U_g[1]=[1],\\
&\text{no isotypic projection and no orthogonal amplification.}
\end{aligned}}
\]

Four previously separate premises collapse into it or disappear, and a fifth turns
out to be a theorem:

| Premise | Was | Now |
|---|---|---|
| \(H_{\rm IM}\): \(1_{\rm APS}\mapsto[\mathcal V_{16}^X]\) | open bridge axiom | **dissolved** — \(W\) is no longer the origin of families |
| \(m=1\) / one-orbit | open | **dissolved** into \(P^{\rm cov}_{\rm GNS}\) (§4) |
| \(A_{\rm reg}\): regular local system | postulate | **derived** — it *is* \(\mathcal E_p\) (§3) |
| \(G_{\rm ind}\): index = generation multiplicity | interpretive input | **demoted** to a compatibility check (§6) |
| \(H_{\rm full}\): carrier preserves the complete \(A_+\)-action | open | **theorem** on this branch (§2) |

Net: **five premises → one.** No new mathematics was required for four of the five;
the fifth (§2) is a short Brauer-group argument that appears not to have been made
before in this programme.

---

## 1. Setting

\(T^*\) is the binary tetrahedral group, \(|T^*|=24\). Its commutator subgroup is
\(Q_8\) (certified, R1b), so

\[
T^{*\rm ab}=T^*/Q_8\cong\mathbb Z_3,
\qquad
H_1(M;\mathbb Z)\cong\mathbb Z_3,
\]

and the canonical connected threefold cover is \(p:\widetilde M=S^3/Q_8\to M\) with
deck group \(G=\mathbb Z_3\). On the homogeneous branch the cover extends to
spacetime as a product,

\[
\widetilde X\simeq\mathbb R\times\widetilde M
\xrightarrow{\ p_X\ }
X\simeq\mathbb R\times M ,
\]

which is the whole point: **the interior-cover obstruction that kills the bulk route
on \(W\) is absent on \(X\)**. There, \(\delta_{\rm cov}[p]\ne0\) in
\(H^2(W,M;\mathbb Z_3)\); here the cover simply exists.

---

## 2. \(H_{\rm full}\) is a theorem, not a premise

Round 5 §7 listed as its first missing input: *the stable physical carrier must
actually preserve the complete \(A_+\)-action*, where

\[
A_+=e_+\operatorname{Cl}^0_{10,\mathbb C}\cong M_{16}(\mathbb C)
\cong\operatorname{End}(V_{16}),
\]

noting correctly that this "does not follow from an unsplit Azumaya/stable class".
It does follow here, from the topology of \(M\).

**Cohomology.** For a spherical space form \(S^3/\Gamma\) with \(\Gamma\) acting
freely, \(H_*=(\mathbb Z,\Gamma^{\rm ab},0,\mathbb Z)\). Universal coefficients give

\[
H^*(M;\mathbb Z)=(\mathbb Z,\ 0,\ \mathbb Z_3,\ \mathbb Z).
\]

The \(\mathbb Z_3\) sits in \(H^2\); **\(H^3(M;\mathbb Z)\cong\mathbb Z\) is
torsion-free** (R2).

**Splitting.** \(\mathcal A_+\) is a bundle of algebras with fibre
\(M_{16}(\mathbb C)\), i.e. an Azumaya algebra, classified by a \(PU(16)\)-bundle.
From \(1\to U(1)\to U(16)\to PU(16)\to1\) the obstruction to lifting is
\(W_3\in H^3(X;\mathbb Z)\), and it is 16-torsion. Since \(X\simeq\mathbb R\times M\)
is homotopy equivalent to \(M\) and \(H^3(M;\mathbb Z)\) is torsion-free,

\[
W_3=0,
\qquad
\operatorname{Br}(X)=\operatorname{Tors}H^3(X;\mathbb Z)=0 .
\]

Every Azumaya algebra on \(X\) is therefore \(\operatorname{End}(V)\) for an honest
vector bundle \(V\). **\(H_{\rm full}\) holds** (R3).

**The residual ambiguity is exactly the labelling convention.** Splittings form a
torsor over \(\operatorname{Pic}(X)=H^2(M;\mathbb Z)=\mathbb Z_3\), since
\(\operatorname{End}(V)\cong\operatorname{End}(V\otimes L)\). So \(V_{16}\) is
determined up to a **deck-character twist** — the global relabelling
\(a\mapsto a+1\) (R3b). Harmless for the family count; it is precisely the
generator-orientation convention that the audit (§2.5) requires to be fixed once
and used identically in the kinematic and spectral-action halves. Two loose ends
turn out to be the same loose end.

**Scope, stated honestly.** This argument uses \(X\simeq\mathbb R\times M\). It is a
theorem *on the homogeneous branch* — which is exactly the branch on which
\(P^{\rm cov}_{\rm GNS}\) is formulated, so the architecture is self-consistent; but
it does not transfer automatically to a spacetime with cosmological topology
\(\Sigma_{\rm cosm}\ne S^3/T^*\), where \(H^3(X;\mathbb Z)\) may acquire torsion.
Any such extension must recheck \(W_3\).

---

## 3. What the cover gives: \(A_{\rm reg}\) derived

The conditional expectation \(E_p(f)(x)=\tfrac13\sum_{y\in p^{-1}(x)}f(y)\) is the
unique normalized deck-invariant one. Completing \(C(\widetilde M)\) in
\(\langle f_1,f_2\rangle_A=E_p(f_1^*f_2)\) gives a rank-three finite projective
Hilbert \(C(M)\)-module \(\mathcal E_p\), fibrewise \(L^2(\mathbb Z_3)\), so

\[
\mathcal E_p\cong\ell_0\oplus\ell_1\oplus\ell_2=K_{\rm reg},
\]

and \(C(\widetilde M)\rtimes\mathbb Z_3\cong\mathbb K_A(\mathcal E_p)\) with
\(\mathcal E_p\) implementing the Green–Rieffel Morita equivalence.

Combining with §2: by \(H_{\rm full}\), \(K=\operatorname{Hom}_{A_+}(V_{16},E_{\rm P})\)
and evaluation \(V_{16}\otimes K\xrightarrow{\sim}E_{\rm P}\) (Morita), so
\(K_L\cong K_R\cong K\) on the entire atom — the same family module on every quark
and lepton component, not assumed but forced. Under \(P^{\rm cov}_{\rm GNS}\),
\(K=K_{\rm reg}\).

The regular local system is therefore not a postulate about the physical bundle. It
is the canonical object attached to the cover, and \(P^{\rm cov}_{\rm GNS}\) is the
statement that physics uses it.

---

## 4. Multiplicity: why \(m=1\) is no longer separate

The old obstruction: a full groupoid action forces equal character multiplicities
but not their common value; \(K\cong\mathcal E_p\otimes F\) with
\(\operatorname{End}_{C(\widetilde M)\rtimes G}(K)\cong\operatorname{End}(F)\), so
\(mK_{\rm reg}\) survives at a point and \(K_{\rm reg}\otimes F\) over a base.

Two clauses of \(P^{\rm cov}_{\rm GNS}\) close both gaps:

- *imprimitivity bimodule* \(\Rightarrow\) \(\operatorname{End}_{\rm fam}(K)=\mathbb C\)
  \(\Rightarrow\) \(\operatorname{rk}F=1\) (R5);
- *deck-covariant pointed vector* \(U_g[1]=[1]\) \(\Rightarrow\) the literal
  untwisted \(\mathcal E_p\), removing the residual line.

These are not extra assumptions bolted on. They are what "minimal deck-covariant
pointed GNS module" means; the premise is one sentence, and the sentence names a
canonical object rather than postulating an abstract \(K_{\rm reg}\) or a bare
rank-three multiplicity. That is the substantive difference from the old ledger.

---

## 5. Reality

Complex conjugation gives \(J_p:\ell_a\to\ell_{-a}\), fixing \(\chi_0\) and swapping
\(\chi_1\leftrightarrow\chi_2\) (R4b) — the same involution as SC336's swap isometry,
which explains \(\eta(\chi_1)=\eta(\chi_2)\). \(K_{\rm reg}\) is \(J\)-stable and the
real physical completion is

\[
\bigl[V_{16}\otimes K_{\rm reg}\bigr]\oplus
\bigl[\overline V_{16}\otimes\overline K_{\rm reg}\bigr].
\]

The cover coefficient must remain **external** to the locally fluctuated observable
algebra; making \(\mathbb C^3\) or \(M_3(\mathbb C)\) a fluctuated observable either
superselects sheets or introduces an unwanted continuous family gauge sector.

---

## 6. The K3/APS layer becomes a check

The three sector operators have index one each, so the total for the regular
assignment is 3 (R6) — matching the cover rank. This is a genuine, nontrivial
consistency check between two unrelated constructions.

It is **not** a derivation of the count, for the reason established in the audit
(D1): every rank-three assignment gives total index 3, because each sector carries
its own bulk term and \(B_0-B_1=\tfrac23=(\eta_0-\eta_1)/2\) exactly. The index
layer cannot distinguish assignments; it can only agree or disagree with the count.

Two independent things now select the regular assignment, and they should be kept
independent:

1. \(P^{\rm cov}_{\rm GNS}\) — the cover gives \(K_{\rm reg}\) directly;
2. SC336 (revised) — of the ten rank-three abelian flat assignments, only the
   regular one admits a rank-three \(\mathbb Z_3\)-graded Majorana form.

Route 2 does not presuppose route 1: it works on an arbitrary rank-three abelian
assignment and uses only Majorana nondegeneracy. Having two disjoint arguments for
the same conclusion is worth more than either alone, and neither should be quietly
folded into the other.

---

## 7. Interaction with D2

This reorganisation is what makes the audit's **RA** resolution of D2 survivable.

Under RA the colour-period condition \(\Sigma\perp A_2\) is dropped, so
`thm:period-fixed-selection` loses its hypothesis and the K3 sector triple stops
being the origin of the family count. That would be fatal if the K3 layer were the
only route. It is not: §3 supplies the count from the cover, and §6 keeps the K3
layer as a check.

Conversely, the reorganisation *needs* RA. Under the current text the singularity is
\(E_8\), the link is \(S^3/2I\), and \(H_1(S^3/2I)=0\) — there is no threefold
cover, no \(\mathcal E_p\), and \(P^{\rm cov}_{\rm GNS}\) has nothing to refer to.
**Round 7 and the D2 decision are one decision, not two.**

---

## 8. What is still open after this

Unchanged by the reorganisation:

- **the identification** of the homogeneous cover pushforward with the physical
  \(Y^{14}\) matter operator — the one remaining cover-side premise beyond
  \(P^{\rm cov}_{\rm GNS}\) itself, and the honest place to attack next;
- **Majorana nondegeneracy** \(k^R\) (audit §2.3) — now *more* load-bearing, since
  SC336's revised route consumes exactly this;
- **\(\kappa Y_\nu\ne0\)** (audit §2.4);
- **flavour**: exact deck-equivariant Yukawas are commuting circulants, so realistic
  mixing still needs controlled deck breaking or a species-sensitive mediator. The
  reorganisation does not touch this, and should not be advertised as if it did;
- **cokernel vanishing on \(W\)** — now genuinely optional. It is needed only for
  the claim "exactly one unperturbed APS zero mode per sector", which the
  reorganised architecture does not make.

---

## 9. Edit list for the monolith

Blocked on the D2/RA author decision; recorded so it can be executed in one pass.

> **[Status 2026-07-30, added by the audit session: EXECUTED.** The RA decision
> was taken the same day this file was written (2026-07-26, user's call) and
> every site below was edited, followed by a ~100-occurrence downstream sweep in
> five batches; monolith 428 pp, 0 undefined. See `PROGRAMME_AUDIT_2026-07-26.md`
> §6b and `rem:RA-status` in the monolith. This header is retained for the
> record; the blocker no longer exists.]

| Site | Change |
|---|---|
| `thm:period-fixed-selection` | rescope: hypothesis \(\Sigma\perp E_6\) only; conclusion is a compatibility statement, not the family count |
| `cor:derived-period-condition` | drop the step to \(\Sigma\perp E_8^{(1)}\); state the \(E_6\)-only period condition |
| `lem:colour-cap-index-three` | retain as a lattice fact; remove its role as the source of the period condition; add the contraction-type consequence |
| `rem:colour-period-sources` | option (b) does not escape D2 — say so |
| \(G_{\rm geom}\) | withdrawn as a geometric colour placement; colour realised in the fibre/Wilson sector |
| \(G_{\rm ind}\) | demoted from input to check |
| \(A_{\rm reg}\) | from premise to derived (§3), with SC336 as the independent second route |
| reader-guide input ledger | replace the four family-side entries with \(P^{\rm cov}_{\rm GNS}\); note \(H_{\rm full}\) is a theorem (§2) |
| charge conventions | fix the \(\mathbb Z_3\) labelling once, citing R3b — the splitting torsor *is* the convention |
| new section | the cover-descent family theorem, §§1–5 above |

---

## 10. The B-convention binary, closed

`verify_b_convention.py` (6/6). Round 6 isolated one undecided sign,
\(B_{{\rm named},W}=s\,B_{W,\rm out}\), and could not fix \(s\) from the
manuscript's notation. It is fixed by which *gluing formula* the manuscript
uses. `thm:k3-index-localization` asserts

\[
\operatorname{ind}(D_L)=\operatorname{ind}_{\rm APS}(W)+\operatorname{ind}_{\rm APS}(P),
\qquad h=\ker B_M=0,
\]

and that additive splitting is exact **only** in the per-piece outward-normal
convention: there the two eta terms carry opposite signs and cancel. In a
cap-oriented-everywhere convention they would add and the splitting would fail by
\(-\eta(B_C)\) per sector, a nonzero rational. So

\[
\boxed{s=+1.}
\]

**This is the unfavourable branch.** By round 6's table the named APS half is then
\(E_{<0}(B^+_{W,\rm out})\) while the cone transmission half is
\(E_{>0}(B^+_{W,\rm out})\): orthogonal complements. The conformal \((1,0)\)
theorem is a theorem about the **transmission** realization and does *not*
transfer to the named APS operator.

**It is nonetheless harmless, because of §§1–6.** Once the family count comes from
the cover coefficient, the actual APS kernel dimensions on \(W\) stop being
load-bearing; only the *index* is, and that is 3 in both realizations (APS relative
index on \(W\); Kawasaki orbifold index on \(X_0\)). The \((1,0)\) theorem stands as
a statement about the completed orbifold operator, a legitimate independent object.

What must not be claimed: that each sector has exactly one *unperturbed* zero mode
for the named APS operator. For that operator the honest statement remains
\((\dim\ker,\dim\operatorname{coker})=(1+r_a,r_a)\) with \(r_a\) undetermined.
Nothing in the manuscript currently asserts otherwise — its three uses of
"per-sector index one" are index statements, which are correct.

---

## 11. \(P^{\rm cov}_{\rm GNS}\) is itself a theorem

`verify_majorana_and_cover.py` (14/14). The premise can be replaced by a weaker and
far more transparent one.

Suppose the family label is **not a gauged continuous symmetry** — round 4 §4.1
already establishes that fluctuating the family algebra either superselects sheets
or introduces exactly such a sector. Then the family bundle has zero curvature,
i.e. \(K\) is **flat**, hence a 3-dimensional representation of
\(\pi_1(X)=T^*\cong SL(2,3)\). The candidates are:

| type | count | max Majorana rank | Dirac forms at \(s\ne0\) |
|---|---|---|---|
| abelian \(\chi_a+\chi_b+\chi_c\) | 10 | 3 for two of them | 0 for \(3\chi_0\) |
| \(\mathbf1\oplus\mathbf2\) | 9 | **\(\le1\)** | — |
| \(\mathbf3\) (irreducible) | 1 | 3 | 1 |

The nine \(\mathbf1\oplus\mathbf2\) candidates die by nondegeneracy **alone**: the
2-dimensional irreducibles of \(SL(2,3)\) carry no invariant symmetric form (the
untwisted one is quaternionic, its two twists complex), and the cross block cannot
pair. Among the abelian ten the two-form criterion of §12 leaves only the regular
assignment. Only \(\mathbf3\) also survives, and it is what the imported non-abelian
exclusion is for — **one candidate, not a whole class**. Hence

\[
K=\chi_0\oplus\chi_1\oplus\chi_2=p_*\mathbf1=\mathcal E_p
\]

canonically, and the physical operator is the cover pushforward. The premise ledger
becomes: *count three* (I3) + *family label not gauged* + *Majorana nondegeneracy* +
*Dirac charge separation* + *non-abelian exclusion for one candidate*. Every entry
is either already declared or physically transparent, and none is
\(P^{\rm cov}_{\rm GNS}\).

---

## 12. Correction: nondegeneracy alone does not select

An earlier pass this session claimed that Majorana nondegeneracy **alone** forces the
regular assignment, and SC336 was rewritten on that basis. **That was wrong**, and
wrong in the same way as the defect it was repairing (D1): it computed the rank of
the \(0/1\) *support mask* rather than the maximal rank of a symmetric matrix
supported there. The two coincide on every assignment except one — the inert branch
\(3\chi_0\), where the selection rule is vacuous, the support is everything, the mask
has rank 1, and a generic symmetric form has rank **3**.

The corrected statement:

1. **Reality fixes the Majorana charge.** \(J\) sends a charge-\(s\) form to a
   charge-\((-s)\) one, so a \(J\)-compatible Majorana form obeys \(2s_M\equiv0\);
   \(2\) is invertible mod 3, so \(s_M=0\). This is the selection rule
   \(q_i+q_j\equiv0\) — now derived, not chosen.
2. **Nondegeneracy leaves two**: the regular assignment and \(3\chi_0\).
3. **The second form removes the inert branch**, structurally: on \(3\chi_0\) the deck
   acts by a single character, so *every* invariant form has charge zero and no
   second charge is available. A nonzero Dirac form at \(s_D\not\equiv0\) therefore
   vanishes identically there, while the regular assignment carries nonzero forms at
   every charge.

So the criterion is round 4's **two-form theorem**, exactly as `proof_round4` §2 and
`proof_round5` Route A stated it. Both hypotheses are activation-type conditions on
physical operators; neither presupposes \(A_{\rm reg}\), so the derivation still runs
forward. SC336 is now 7/7 (F3 = the reality constraint, F4 = the corrected
generic-matrix scan, F5 = the second form, F7 = de-circularisation and reach), both
papers carry a "why one form is not enough" remark, and the referee response carries
the self-report.

**Lesson worth keeping.** Two defects in one day, both of the form *the computed
quantity is not the claimed quantity* — a boundary term standing in for an index, a
support mask standing in for a rank. When a certificate reduces a claim to a small
matrix computation, check that the matrix being computed is the one the claim is
about.

---

## 13. Item 3 in its own right: Majorana nondegeneracy

The global quantifier is discharged. In every charge sector the regular support is
one diagonal slot plus one transposed off-diagonal pair, with
\(\det=-(\text{off})^2(\text{diag})\), so rank 3 is exactly two scalar conditions.
Both coefficients carry zero net deck charge — they are sections of the **trivial**
flat line — so on a homogeneous deck-covariant vacuum they are *constants*:

\[
\text{nowhere degenerate}\iff\text{nondegenerate at one point}.
\]

At the reality-forced \(s_M=0\) the diagonal slot is the \(J\)-fixed \(\chi_0\) — the
activation condition \(A\ne0\) — and the off-diagonal pair \((\chi_1,\chi_2)\) is
\(J\)-conjugate, so its coefficient is the canonical \(J\)-pairing times the
condensate and is nonzero whenever the condensate is. The dressing
\(\beta_\Delta=w^2\beta_{k^R}\) rescales \(\det\) by \(w^6\) and changes no rank.

Net: \(k^R\) nondegeneracy follows from the activation input already on the books,
plus one Clebsch nonvanishing. The audit's §2.3 estimate ("plausibly closable from
\(A\ne0\) and \(B\ne0\) already in hand") was right.

---

## 14. The one candidate the non-abelian exclusion is asked to kill

Checked, and the import does **not** cover it. The monolith's exclusion is
`thm:clifford-factorisation`: any \(\rho:\Gamma\to SU(4)\times SU(2)_L\times SU(2)_R\)
whose restriction to \(\mathbb Z_3\) is the SM Wilson line and whose commutant is
\(SU(3)_C\times SU(2)_L\times U(1)_Y\) must factor through \(\Gamma\to\mathbb Z_3\).
That is a statement about **gauge** holonomy. The surviving candidate is a **family**
coefficient carrying the 3-dimensional irreducible of \(T^*\), which factors through
\(T^*/\{\pm1\}\cong A_4\) — not through \(T^*/Q_8\) — and contributes commutant
\(\mathbb C\) by Schur, so it neither enlarges nor breaks the gauge group. The scan's
hypotheses simply do not engage it.

It *is* excluded by the character branch of (I4): generation labels sit on the deck
characters, and the 3-dimensional irreducible is not pulled back from the deck
quotient. But (I4) is an input, so this is not an independent exclusion, and §11's
chain should be read as

\[
\text{count three}+\text{not gauged}+\text{nondegeneracy}+\text{Dirac charge separation}
+\underbrace{\text{(I4) character branch}}_{\text{for one candidate only}}
\;\Longrightarrow\;K=\mathcal E_p .
\]

That is still a large improvement — the exclusion was previously carrying ten
candidates and now carries one — but the last step is not premise-free. Both papers
now state this explicitly.

**Named open sub-item.** Either extend the gauge-viability scan to family coefficients,
or find an (I4)-independent reason the 3-dimensional irreducible cannot carry the
family index. Candidates worth trying: the \(Q_8\) part would act on the family index
while acting trivially on the gauge Wilson line, correlating family with the spatial
spin holonomy — that ought to have a spectral or anomaly consequence, and it is the
natural place to look.
