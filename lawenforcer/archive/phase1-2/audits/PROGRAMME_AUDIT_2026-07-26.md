# Full programme audit — monolith + spectral-action (Y14) papers

**Date:** 2026-07-26
**Scope:** `sm_from_lorentzian_metrics_standalone_clean.tex` (the monolith, 1.71 MB,
Jul 18 build) and `spectral_algebra_paper/{y14_spectral_algebra,
y14_finite_geometry_extraction}.tex` (record 32 pp / extraction 26 pp, Jul 23 builds,
packaged as `y14_finite_geometry_package.zip`).
**Sources read:** `PROGRAMME_STOCKTAKE_v94_CURRENT.md` (through Gate 347),
`VERIFICATION_LEDGER_2026-07-16.md`, `interface_work/proof_round{4,5,6}/*`,
both `.tex` files, `scripts/336_regular_family_forcing.py`.
**Authority rule used:** later gates/rounds override earlier narrative; where a paper
and a later interface round conflict, the conflict is itself a finding.

---

## 0. Headline

Two findings dominate everything else, and both are *cross-paper*:

1. **A published theorem has an invalid step.** `thm:forcing` (regular family forced) in
   both Y14 papers rests on an integrality test applied to the wrong quantity. Verified
   independently this session: with the committed index-one-per-sector ledger, **all ten
   rank-three assignments have integer total APS index 3**, so step F2 excludes nothing.
   The *conclusion* survives — but only through the texture step, and only as a
   conditional on an input that is itself downstream of the premise being derived.

2. **The two geometries the programme uses simultaneously are incompatible.** The
   monolith derives \(\Sigma\perp E_8^{(1)}\) with collapsed colour \(A_2\); that forces
   an \(E_8\) contraction with link \(S^3/2I\), whose abelianisation is trivial. Every
   \(\mathbb Z_3\)-deck structure in the programme — the three characters, the
   \(\eta\)-ledger, the generation count, Y14 §9 in its entirety — requires the \(E_6\)
   link \(S^3/T^*\) with \(H_1=\mathbb Z_3\). The manuscript uses consequences of both.

Everything else is a known, honestly-labelled gap. Those two are *defects*, not gaps.

The good news is structural: this session's reading shows that **the two independent
family-side premises collapse into one** on the physical-spacetime-cover route (§2.2),
and that **round 6 has already closed the analytic half of the cokernel problem** (§2.6).
The programme's open surface is smaller than the stocktake suggests — but its integrity
surface is larger.

---

## 1. Verified defects

### D1 — `thm:forcing` step F2 is arithmetically invalid  *(Y14 record + extraction; CRITICAL)*

**Where.** `y14_finite_geometry_extraction.tex:983` (Thm, tagged \[C:I3–I4\]),
mirrored in the record; certificate `scripts/336_regular_family_forcing.py`, check F2.

**What it claims.** For a rank-three abelian flat assignment \(n=(n_0,n_1,n_2)\),
\(\sum n_v=3\), the APS boundary defect differs from the regular one by
\(\tfrac12\sum_v(n_v-1)\eta(\chi_v)=(n_0-1)\cdot\tfrac23\), so *integrality against the
committed index ledger* forces \(n_0=1\), leaving \((1,1,1)\), \((1,2,0)\), \((1,0,2)\).

**Why it fails.** The quantity tested is the boundary term alone. The committed ledger
states that each sector operator has **index one**:
\(\operatorname{ind}D^+_{W,a,\rm APS}=1\) (stocktake §2.3; `COVER_KERNEL_REASSESSMENT`
§3). Therefore each sector's own bulk term is
\(B_a=1+\eta_a/2\), i.e. \(B_0=\tfrac{455}{288}\), \(B_1=B_2=\tfrac{263}{288}\), and

\[
B_0-B_1=\tfrac23=\tfrac{\eta_0-\eta_1}{2}.
\]

The bulk difference **exactly cancels** the \(\eta\) difference. The total index of an
assignment is \(\sum_a n_a(B_a-\eta_a/2)=\sum_a n_a=3\) — an integer for all ten
assignments. F2 holds the bulk term fixed at the regular value while varying only the
boundary term; that is comparing three *different* spin\(^c\) problems as though they
shared a filling, which the no-interior-cover theorem (\(\delta_{\rm cov}[p]\neq0\))
specifically forbids.

**Independently reproduced** (`interface_work/audit_sc336_recheck.py`, this session):

| \(n\) | F2 defect diff | F2 says integral? | true total index | integral? | texture rank |
|---|---|---|---|---|---|
| (0,0,3) | −2/3 | no | 3 | **yes** | 0 |
| (0,1,2) | −2/3 | no | 3 | **yes** | 2 |
| (0,2,1) | −2/3 | no | 3 | **yes** | 2 |
| (0,3,0) | −2/3 | no | 3 | **yes** | 0 |
| (1,0,2) | 0 | yes | 3 | yes | 1 |
| **(1,1,1)** | **0** | **yes** | **3** | **yes** | **3** |
| (1,2,0) | 0 | yes | 3 | yes | 1 |
| (2,0,1) | +2/3 | no | 3 | **yes** | 1 |
| (2,1,0) | +2/3 | no | 3 | **yes** | 1 |
| (3,0,0) | +4/3 | no | 3 | **yes** | 1 |

**This was found on the programme's own side** — `proof_round4/JOINT_BRIDGE_RESOLUTION.md`
§5 states it exactly ("The bulk difference exactly compensates the eta difference …
every rank-three external assignment has total APS index three"). It has not been
propagated to either Y14 paper, and both are shipped: the extraction is packaged, has
been through two referee rounds, and advertises the result in its abstract as the
conversion of a postulate into a consequence.

**Resolution — and it is a clean one.** The last column above is the repair. **The
rank-three \(\mathbb Z_3\)-selection Majorana texture alone selects \((1,1,1)\)
uniquely among all ten assignments** — a strictly sharper cut than F2 ever gave (F2 left
three survivors; the texture leaves one). So:

1. Delete F2 from SC336; replace with an explicit remark that the boundary-defect route
   is unavailable *because* the sector bulk terms compensate (this is worth stating — it
   is a real structural fact, and it forecloses a route a referee would otherwise try).
2. Restate `thm:forcing` as: *given a rank-three Majorana form obeying the \(\mathbb Z_3\)
   selection rule, the regular assignment is the unique rank-three abelian flat
   assignment.* Retag \[C:I4\]; (I3) then supplies only the count three, not the
   assignment.
3. **De-circularise the input.** The current premise ("the committed 2+1 texture") is
   downstream of \(A_{\rm reg}\), which is the circularity round 4 flags. Replace it
   with the weakest sufficient physical statement: *no right-handed neutrino is exactly
   massless* (equivalently: \(\operatorname{rank}M_R=3\), i.e. all three families see
   the seesaw). That premise is observationally motivated, is **not** derived under
   \(A_{\rm reg}\), and does the whole job. The derivation then genuinely runs
   forward.
4. Rewrite the surrounding prose ("What had been a physical postulate … is thereby a
   consequence of committed structure") and the (I3) input paragraph, whose text
   currently reads "the integrality that Theorem 4.x consumes".
5. Re-issue the package (sha256, appendix counts, response-letter erratum).

Net effect on the paper: the theorem gets *stronger* (unique, not three-then-two) and
its input gets *cleaner*. This is a strict improvement, not a retraction. It should be
done before any further distribution.

---

### D2 — The \(E_6\)/\(E_8\) contraction is over-determined  *(monolith; CRITICAL, propagates to Y14)*

**Where.** `lem:colour-cap-index-three` (`…tex:5332`), `cor:derived-period-condition`
(`:5362`), `rem:colour-period-sources` (`:5386`), against 244 uses of \(S^3/T^*\) as
the boundary link.

**The chain as written.**
\(\;[E_8:A_2\oplus E_6]=3\), ranks add, so
\(\Sigma\perp E_8^{(1)}\iff\Sigma\perp E_6\ \text{and}\ \Sigma\perp A_2\).
The cap half is derived in the zero-size-cap limit; the colour half comes from the
geometrisation carrier \(G_{\rm geom}\) (colour roots represented by collapsed \(A_2\)
classes — collapsed is required, it is what makes the gauge bosons massless). The
corollary therefore concludes \(\Sigma\perp E_8^{(1)}\).

**The problem.** If both root blocks are orthogonal to the Kähler class, every one of
the 240 \(E_8\) roots is a \((-2)\) class orthogonal to it, hence \(\pm\)effective and
supported on the exceptional locus. The contracted configuration is then \(E_8\), whose
link is \(S^3/2I\) with \(2I^{\rm ab}=0\). Equivalently: \(A_2\oplus E_6\) has index 3
inside a *primitive* \(E_8\) summand, so it cannot be the full exceptional lattice of a
K3 with exactly an \(A_2\) point and an \(E_6\) point — the index-3 glue classes force
more contraction.

But \(H_1(S^3/2I)=0\). No deck \(\mathbb Z_3\), no three characters, no
\(\eta\)-ledger, no character branch, no Y14 §9. The mechanism that produces three
generations requires the \(E_6\) link \(S^3/T^*\), \(T^{*\rm ab}=\mathbb Z_3\).

**Status.** Surfaced by the programme itself in `proof_round6/named_root_chamber_audit.md`
and `COVER_KERNEL_REASSESSMENT` §4.3 ("the current text uses consequences of the first
and third simultaneously"). Not in the manuscript. `rem:colour-period-sources` addresses
a *different* question (which source supplies \(\Sigma\perp A_2\)), not the contraction
type.

**Lattice check executed** (`interface_work/audit_d2_nikulin.py`, 14/14):

| Check | Result |
|---|---|
| \([E_8:A_2\oplus E_6]=3\), \(d(A_2)d(E_6)=9\), both discriminants \(\mathbb Z/3\) | confirmed |
| **common perp of \(A_2\) and \(E_6\) in \(\mathbb R^8\) is \(\{0\}\)** | **confirmed — the tension is airtight** |
| \(240-6-72=162\) mixed roots, splitting **81 + 81** across the two nontrivial cosets; all \(A_2\) and \(E_6\) roots in the trivial coset | confirmed |
| Nikulin existence + uniqueness for \(A_2{\oplus}E_6\), \(E_6\) alone, and \(E_8\) into \(\Lambda_{\rm K3}\) | all three pass |

Two consequences, and the second kills the repair proposed in the first draft of this
audit:

1. Because \(A_2\) and \(E_6\) span \(E_8\) **rationally**, no Kähler direction can
   collapse both blocks without collapsing all 240 roots. The tension is not a modelling
   artefact and cannot be evaded by re-reading the period condition. Note this also
   disposes of the paper's own `rem:colour-period-sources` option (b) — "retain
   \(\Sigma\perp A_2\) as a named period hypothesis without interpreting the classes as
   physical gauge bosons". Interpretation is irrelevant; the collapse is forced.

2. **The three generations *are* the three cosets of \(A_2\oplus E_6\) in \(E_8\).** The
   162 mixed roots split 81 + 81, which is exactly `thm:period-fixed-selection`'s "one
   81-element orbit per sector, each of per-sector index one". So the generation
   mechanism lives in the \(E_8\) **saturation**, not in the abstract branching.

**Resolutions, re-ranked after the check.**

- ~~**(R1) Primitive \(A_2\oplus E_6\)** (colour in one \(E_8\) summand, cap in the
  other).~~ **Dead.** Lattice-theoretically fine — Nikulin gives existence and
  uniqueness, complement \(U^3\oplus E_6(-1)\oplus A_2(-1)\), rank 14, signature (3,11),
  discriminant \((\mathbb Z/3)^2\) — but it deletes all 162 mixed roots from \(NS\), and
  those are the sector orbits. It buys the \(S^3/T^*\) link at the cost of the family
  count. Recorded so it is not re-attempted.

- **(RA) Drop the colour-period condition \(\Sigma\perp A_2\); keep \(\Sigma\perp E_6\)
  only.** *This is the surviving repair.* \(E_6(-1)\) alone embeds primitively and
  uniquely, complement \(U^3\oplus A_2(-1)\oplus E_8(-1)\), rank 16, signature (3,13),
  discriminant \(\mathbb Z/3\). The singularity is \(E_6\), the link is \(S^3/T^*\), the
  deck \(\mathbb Z_3\) and the three characters survive, and colour \(A_2\) is still
  present in \(NS\) — just not collapsed, so colour is realised in the fibre/Wilson
  sector rather than geometrically.
  *Cost:* \(G_{\rm geom}\) is withdrawn as a geometric colour placement;
  `thm:period-fixed-selection` loses its hypothesis; the K3 sector triple stops being the
  **origin** of the family count and becomes a compatibility/index check.
  *Where the count then comes from:* the cover route, \(P^{\rm cov}_{\rm GNS}\) — which
  is exactly what `proof_round6` independently recommends on entirely different grounds
  ("generation rank three comes from the physical cover coefficient; the APS/K3 sector
  triple is a nontrivial compatibility and index check"). **Two independent lines reach
  the same architecture.** That convergence is the strongest argument available for it.

- **(R2) Two-geometry with an explicit correspondence.** Keep the \(E_8\) ledger as
  arithmetic bookkeeping and the partial-\(E_6\) cap as the local geometry, joined by a
  named map. Viable fallback; adds an interface.

- **(R3) Contract full \(E_8\), abandon the \(\mathbb Z_3\) cover.** Consistent and fatal
  to the generation mechanism. Recorded for completeness.

**Do not** proceed with round 6's conditional orbifold theorems, or re-issue Y14, until
this fork is decided — every one of those theorems is stated on "a partial-\(E_6\)
orbifold K3" that the monolith does not currently license.

**Honest note on what RA costs.** Under RA the programme loses its most-advertised
derivation — three generations from the period-fixed action minimisation — and replaces
it with a premise (\(P^{\rm cov}_{\rm GNS}\)) on a canonical object. That is a real
demotion, and it should be presented as one. The compensation is that the K3 arithmetic
becomes an *independent check* that the cover-derived count reproduces, which is a
stronger evidential position than a single chain carrying the result alone.

---

## 2. Open gaps — monolith

### 2.1 Family bridge I: index-to-matter  *(open; the paper's single largest premise)*

An APS index unit is not a physical chiral atom. The 14-dimensional Clifford theorem
fixes the *fibre* of a physical atom as \(V_{16}\); it does not say an auxiliary index
unit becomes one. Formally: after imposing \(H_{\rm IM}:1\mapsto[\mathcal V_{16}^X]\)
the character-linear stable map is unique, but every \(\Psi_m=m[\mathcal V_{16}^X]
\alpha_X\) has identical additivity and module properties — the axioms cannot select
\(m=1\). Boundary data cannot fix it either: \(W\to W\#K3\) leaves the boundary symbol
unchanged and shifts the index (`proof_round4` §1).

**Routes.**
- **(a) Physical-spacetime cover descent** — the strongest. On the homogeneous branch
  \(X\simeq\mathbb R\times M\) the threefold cover *does* exist (\(\widetilde X=\mathbb
  R\times\widetilde M\)), so \(p_{X*}p_X^*D_X\cong D_X\otimes1_{\mathcal E_p}\) is one
  genuine physical operator with coefficient rank three. \(W\) becomes a compatibility
  ledger rather than the origin of families. This route replaces \(H_{\rm IM}\) *and*
  the multiplicity premise with the single \(P^{\rm cov}_{\rm GNS}\) (§2.2).
- **(b)** State \(H_{\rm IM}\) as the one named bridge axiom of a standalone paper.
- **(c)** Construct a relative-bordism/KK functor realising \(1_{\rm APS}\mapsto
  V_{16}^X\). No concrete attack identified; parked.

### 2.2 Family bridge II: multiplicity  *(open — but collapsing into 2.1)*

Two perfect charged pairings of distinct \(\mathbb Z_3\) charge construct the character
translation \(U_{s,t}\) and give \(K\cong m K_{\rm reg}\) at a point, \(K_{\rm reg}
\otimes F\) over a base. Neither the pairing theorem nor Clifford irreducibility gives
\(m=1\); over a base a residual line bundle \(F\) survives even at fibrewise rank three.

**Route.** Round 6 §1 closes this *on the cover route*: requiring the coefficient to be
an imprimitivity bimodule reduces \(F\) to a line, and the deck-covariant pointed GNS
vector \([1]\) (fixed by every deck unitary, no isotypic projection, no orthogonal
amplification) pins the literal untwisted module \(\mathcal E_p\).

> **This is the key structural observation of the audit.** On the physical-spacetime
> cover route, gaps 2.1 and 2.2 are **one** premise, \(P^{\rm cov}_{\rm GNS}\), and that
> premise names a canonical object rather than postulating an abstract \(K_{\rm reg}\).
> The programme should reorganise around this. Two vague premises → one sharp one is
> the biggest available reduction in the input ledger, and it costs no new mathematics.

**Remaining work:** show that \(P^{\rm cov}_{\rm GNS}\) is forced by (or at minimum
consistent with) the spectral action on \(Y^{14}\) — i.e. that the physical matter
operator *is* the homogeneous cover pushforward. That identification is the last
cover-side premise.

### 2.3 Majorana nondegeneracy  *(open; sharp)*

\(\beta_\Delta=w^2\beta_{k^R}\): dressing multiplies by a scalar and preserves the seed
rank, so "perfection" is proved exactly when it is assumed. The regular-charge selection
rule fixes *support*, not determinant — the allowed matrix
\(\begin{psmallmatrix}0&1&0\\1&0&0\\0&0&0\end{psmallmatrix}\) is singular.

**Route.** Prove \(k^R\in\Gamma(\operatorname{Sym}^2K^\vee\otimes\chi_{s_M})\) nowhere
degenerate. Cheapest honest version: show the two independent allowed entries
(\(A=M_{ee}\), \(B=M_{\tau\mu}\)) are simultaneously nonzero — \(B\neq0\) is the
pseudo-Dirac pair, \(A\neq0\) is already the declared activation input. If both are
established, \(\det\neq0\) is immediate and this gap closes. *Worth an hour; it may
already be in hand and merely unassembled.*

### 2.4 Neutrino-map activation \(\kappa Y_\nu\neq0\)  *(open; likely irreducible)*

The finite geometry admits \(\kappa=1, Y_\nu=0, Y_e=Y_u=Y_d=1\) with a perfectly good
Higgs sector. Even \(Y_\nu=Y_u\) does not help without \(Y_u\neq0\).
**Route.** Promote to a vertical-Dirac nondegeneracy axiom, or accept it as empirical.
Do not present the metric–Higgs intertwiner as producing a nonzero neutrino map.

### 2.5 Charge-convention unification  *(open; mechanical but load-bearing)*

Total field holonomy ≠ charge of the induced external family bilinear. With bare
\(\Delta\)-line degree \(d\): \(s_M=2d\), \(s_D=d-t_\Phi\). The monolith's
\((s_M,s_D)=(1,2)\) is the globally inverted \(d=2,\,t_\Phi=0\) convention; a bare metric
Wilson eigencomponent instead gives a charge-*zero* Dirac form. Four choices must be
fixed once and used identically in the kinematic and spectral-action halves: coefficient
vs determinant line; generator orientation; a single left-handed Weyl convention for
\(M_R\) and \(m_D\); whether \(\ell_a^X\) exists globally or is an external label.

### 2.6 Cokernel vanishing on \(W\)  *(analytic core CLOSED this week; four hypotheses left)*

Index one gives \((\dim\ker,\dim\operatorname{coker})=(1+r_a,r_a)\); \(r_a=0\) does not
follow from index + gap + cap invertibility, and root norm alone is insufficient
(\(E_n=\mathcal O(C+nF)\) has \(c_1^2=-2\), index 1, dimensions \((n+1,n)\)).

**Round 6 closed the hard part.** `conformal_kernel_transfer.md` gives an explicit
conformal productization \(g_P=e^{2\omega}g_K\), flat near the quotient point and an
exact product across \(M\), with twisted conformal covariance
\(D_{g_P,A}^\pm(e^{-3\omega/2}\beta^\pm_\omega\psi)=e^{-5\omega/2}\beta^\mp_\omega
D^\pm_{g_K,A}\psi\) preserving chiral kernels *and* domains. No spectral-flow or
no-crossing theorem is needed. Combined with the compact Kähler-orbifold root-line
vanishing, \(\ker D^+_{W,\rm tr}=\mathbb C\), \(\operatorname{coker}=0\).

**What remains, all named and finite:**
1. the \(E_6\)/\(E_8\) geometry choice — **this is D2**;
2. identify the explicit chamber representatives \(0,e_+,e_-\) with named global
   \(\pi\)-nef McKay full transforms and prove rigid effectivity;
3. define the named boundary normal sign. If \(B_{\rm named}=-B_{W,\rm out}\) the
   transmission and APS halves coincide and the theorem transfers; if
   \(B_{\rm named}=+B_{W,\rm out}\) they are opposite and it gives nothing. The
   \(+\rho/2\) Wilson correction supports the outward reading but does not settle it.
   **This is a one-paragraph convention audit with a binary outcome — do it first, it
   gates the value of everything else in this item.**
4. show the conformally productized operator is the action-selected one. The local
   flattening is *not* compatible with a Ricci-flat/hyperkähler metric (Einstein
   analyticity would force global flatness) nor with a harmonic \(U(1)\) connection
   (unique continuation). So either the physical selection tolerates a conformal class
   of representatives, or a separate comparison is needed. **This is the real residual
   risk in an otherwise closed argument** and should not be glossed.

Note also: stable chirality does **not** need cokernel vanishing. If the paper only
claims net chirality, this whole item is optional. It is required only for "exactly one
unperturbed zero mode per sector".

### 2.7 Flavour  *(three failed benchmarks; the route is named but unbuilt)*

- Gate 343: bounded 14-parameter full-matrix fit, standardized RMS **13.30**.
- Gate 346: +1 oriented tensor \(i[X,C]\), \(\chi^2\) 3538→2298, RMS **10.72**, 1.10 dex
  mass miss; the winning tensor's amplitude is set by the Dirac-neutrino scale and so
  cannot simultaneously repair the down sector.
- Gate 347: renormalizable \((1,2,2)\oplus(15,2,2)\). Unrestricted branch is
  tree-surjective but costs 72 raw Yukawa entries; the predictive two-Hermitian-spurion
  branch keeps 14 inputs but PS sum rules with tiny Dirac neutrinos force charged sectors
  nearly \(\propto Y_u\): RMS **321.93**, essentially zero CKM angles.

**Route (the stocktake's, and I agree with it):** a parameter-counted Majorana/seesaw
completion of the two-spurion \(H_{15}\) branch — \(Y^D_\nu\) at the up scale, smallest
physically sourced symmetric \(M_R\), with **source representation, scale, flavour tensor
and parameter count declared before fitting**. Then sequential seesaw matching, run the
Weinberg operator with the charged Yukawas, and refit. The discipline matters: a free
complex symmetric \(M_R\) just relocates the 72-parameter problem.

**Honest fallback if that fails:** declare the flavour matrices as input and delete every
forward-flavour claim. The programme survives this; the paper's credibility does not
survive keeping the claims.

### 2.8 Gate-6 predictive matching  *(open; structurally blocked)*

G6-C (consistent low-energy EFT) is conditionally closed; G6-P (predictive matching from
the bundle) is open. Exact results exist for the tree mediator threshold
\(\Delta C^{\rm tree}=-L^T(M^2)^{-1}L\) and the one-loop vector/scalar gauge threshold
\((\delta D_L,\delta D_R)=(1,-3)/12\pi\) at the mass-matched point. Missing: heavy-field
Yukawa/quartic 1PI matching, Wilson/KK and ALE blocks, and — the blocker — a
*microscopic derivation of the Gate-342 action itself*. G6-P cannot close while its
matching action is constructed rather than derived. Say so plainly in the manuscript.

### 2.9 Vacuum and mediators  *(constructed, not derived; several routes closed negative)*

Bare parent vacuum has \(a=c=0\) against required \(a>2\mu,c>1/2\). Closed negative:
Wilson-framed BPST saddle inadmissible; Gaussian normal theory has rank-two static
susceptibility but no pole (\(\Lambda_{\rm bare}=0_{2\times2}\)); one matched collective
source gives rank ≤ 1; canonical normal projectors do not descend to tangent cohomology
on the affine-\(E_6\) instanton moduli (\(L_{\rm can}=0_{24\times2}\)). Two positive
massive real singlet mediators are the smallest symmetry-preserving completion — as new
EFT field content, 16 new real parameters (20 with the four species normalizations).
**No route identified.** Label as constructed EFT and stop searching in the same sectors.

### 2.10 Spectral action, cosmology, absolute scales  *(reopened)*

Physical spinor Plancherel moments invalidate the earlier scalar-moment closure — old
\(\kappa\), \(\lambda_{\rm PS}\) and downstream precision claims are reopened unless
independently rederived. The dynamical \(R^2\) coefficient vanishes at \(a_4\)
(structural \(\gamma=0\)), so Starobinsky \(M_S\) is undefined and \((n_s,r)\) are
retracted. CC magnitude is a confirmed no-go with the present apparatus.
\(\Lambda_{\rm det}\) remains a factor-2 forward band with a calibrated 4th figure.
**Route:** none needed — these are correctly closed negative. The work is *editorial*
(§3).

---

## 3. Document integrity — monolith

The 2026-07-16 adversarial ledger left **41 distinct defects** (52 survivors, merged).
Spot-checks this session:

- **FIXED.** `prop:small-p-instability`: `rem:smallp-baseline` (`:22003`) now states the
  \(W_R=I\) baseline problem explicitly and gives the \(r\)-committed replacement
  (\(\Delta V<0\) for \(p=5..11\) at \(r=25/106\)). Good model for the rest.
- **NOT FIXED — SC249/Starobinsky consumer campaign.** The *source* at `:12191` carries
  its `[DOWNGRADED (SC249…)]` bracket, but consumers still read as live predictions:
  `:15155` "the framework's local Starobinsky predictions (\(n_s\approx0.964\),
  \(r\approx0.004\))" under the heading *Falsifiable predictions*; `:15193` "unchanged
  across all scenarios"; `:15521` "The framework's predictive content for CMB-scale
  observables is exhausted at \(n_s\approx0.964\), \(r\approx0.004\)". Also `:15000`,
  `:15062`. This is precisely the ledger's complaint ("your bracketing pass hit the
  sources and missed every consumer") and it is the single most referee-visible defect
  left: a retracted prediction still advertised as a falsifier.
- **ACKNOWLEDGED BUT UNRECONCILED.** `:738–741` — the paper itself says \(A^{\mathfrak
  m}=0\) is listed as an input in the reader guide and as a derived consequence at
  §scope item (iv), "the two statements have not been reconciled". Decide it.
- **Three inconsistent input ledgers** (reader-guide "Remaining non-derived inputs" vs
  `rem:gen-stability` vs `sec:scope`) — the first omits premise (b), the ≥1-generation
  input and the stationary-phase principle; the second re-imports topology/orientation
  and asserts "three generations" unhedged.

**Also:** the manuscript is dated Jul 18 and does not contain *any* of interface rounds
4–6 (Jul 23–26) — including D1, D2, the conformal-transfer closure, the charge-convention
correction, and the SC336 refutation. The paper's family narrative is currently the
pre-round-4 one.

**Route.** One focused pass, in this order: (1) SC249 consumer sweep; (2) the
\(A^{\mathfrak m}\) decision; (3) ledger reconciliation into a single authoritative input
list; (4) propagate rounds 4–6; (5) the remaining ~35 ledger items. Estimated: a day for
1–3, longer for 4. **Do not add phenomenology before this.**

---

## 4. Open gaps — Y14 papers

| # | Gap | Status | Route |
|---|---|---|---|
| Y1 | `thm:forcing` F2 invalid | **defect (D1)** | delete F2, keep texture step, retag \[C:I4\], replace premise with "\(\operatorname{rank}M_R=3\)"; re-issue package |
| Y2 | (I4) circularity — character branch, non-abelian exclusion and 2+1 texture are all imported from where they were derived under \(A_{\rm reg}\) | open | the Y1 repair fixes this if the premise is replaced by the seesaw-rank statement; otherwise state the circularity in §scope |
| Y3 | Relative KKO packaging of the selection chain | open (formalisation only) | single relative KKO class for \(\A_{\rm SM}\to\A_N\to\A_{\rm PS}\); complex and real Fredholm dressings already exist (SC337/SC352), so this is write-up-grade |
| Y4 | Complete-carrier \(D_2^\pm\) moment extension; \(\Sigma^3\) and \(\mathbb R^+\) conformal folding | open | the only live computation left in the moment sector; \(f_6/f_5\), \(f_7/f_6\) exist on the principal branch |
| Y5 | (I6) \(O(1)\) toy↔committed quartic dictionary | open | fix the normalisation once against the committed \(\lambda(\Lambda_{\rm PS})=0.0176\); SC334 showed the ratio is exactly linear, so this is a single constant |
| Y6 | (I1)–(I7) generally | declared | each is honestly declared with a provenance appendix; no action beyond keeping them true |
| Y7 | **Exposure to D2** | **new** | (I3)'s \(\eta\)-ledger and all of §9 presuppose the \(S^3/T^*\) link. If D2 resolves as R3, Y14 §9 is void. Add an explicit dependency line to §scope |

The Y14 papers are in materially better shape than the monolith: typed claim tags, 34
certificates / 410 checks, pinned requirements, CI, a manifest, and a de-Truing pass that
*reduced* the advertised count (430→410) for honesty. Y1 is the exception, and it is
exactly the kind of defect that survives referee rounds because the arithmetic inside the
step is correct — only the quantity is wrong.

---

## 5. Cross-paper coherence

| | Issue |
|---|---|
| **X1** | `thm:forcing` (Y14, current, shipped) vs `proof_round4` §5 (monolith side, current) reach opposite verdicts on the same argument. Both are live programme documents. Adjudicated here in favour of round 4. |
| **X2** | D2 propagates from monolith geometry into Y14 (I3)/(I4) and thence into §9 flavour, §10 activation and the \(\eta\)-ledger. Y14 currently has no dependency line for it. |
| **X3** | *Consistent:* Y14's SC330 \(\eta\)-ledger is what round 4 uses to compute \(B_a\); the two agree exactly (167/144, −25/144, sum rule 0, covering identity 13/16), and SC330 has four independent confirmations including Cisneros-Molina. The \(\eta\) arithmetic is the most solid thing in the programme. |
| **X4** | The extraction paper is standalone and cites no internal notes; the record still cites the monograph. If D2 forces a geometry change, only the record needs re-derivation — the extraction needs an input restatement. That separation is working as designed. |

---

## 6. Ranked programme

**Tier 0 — integrity, do before anything else (days, not weeks)**

1. **D1 repair** in both Y14 papers + SC336 + package re-issue. Verified, cheap,
   strengthens the result.
2. **D2 decision — check done, R1 eliminated.** The lattice run
   (`interface_work/audit_d2_nikulin.py`, 14/14) leaves **RA** as the only repair that
   keeps the \(\mathbb Z_3\) deck: drop \(\Sigma\perp A_2\), keep \(\Sigma\perp E_6\),
   demote the K3 sector triple to a compatibility check, and take the family count from
   \(P^{\rm cov}_{\rm GNS}\). This is an author decision, not a calculation — it
   withdraws \(G_{\rm geom}\) and rescopes `thm:period-fixed-selection`.
3. **SC249 consumer sweep** + \(A^{\mathfrak m}\) reconciliation + single input ledger in
   the monolith.

**Tier 1 — the reductions that are actually available**

4. **Reorganise the family argument around \(P^{\rm cov}_{\rm GNS}\)** (§2.2). Two
   premises → one, on a canonical object. This is the largest honest reduction in the
   input ledger currently available and needs no new mathematics.
5. **The \(B\)-convention audit** (§2.6 item 3). One paragraph, binary, gates the value
   of the entire round-6 arc.
6. **Majorana nondegeneracy** (§2.3) — plausibly closable from \(A\neq0\) and \(B\neq0\)
   already in hand.

**Tier 2 — real work with a named route**

7. Seesaw completion of the two-spurion \(H_{15}\) branch, parameters declared first.
8. Round-6 residuals: named global full transforms + rigid effectivity; the
   action-selected-vs-conformal-representative question (§2.6 item 4).
9. Y14: relative KKO packaging; complete-carrier \(D_2^\pm\) moments; the quartic
   dictionary.

**Tier 3 — accept and label**

10. Index-to-matter as a named axiom if route (a) fails; \(\kappa Y_\nu\neq0\) as a
    nondegeneracy axiom; mediators as constructed EFT; G6-P as open pending a derived
    matching action; CC magnitude, Starobinsky and absolute-scale precision as closed
    negative.

**Do not resume:** further Gaussian-determinant / composite-pole / unselected-instanton
scans; dimension-vector enlargement without a new intertwiner; cover/groupoid/
spectral-section attempts to evade the no-interior-cover theorem; CC-magnitude searches
with the present apparatus.

---

## 6b. Execution log — 2026-07-26

| Item | Status |
|---|---|
| **D2 lattice check** | **DONE.** `interface_work/audit_d2_nikulin.py` 14/14. R1 eliminated; **RA** is the only surviving repair. Tension confirmed airtight. Author decision still required to apply it. |
| **D1 repair** | **DONE.** SC336 rewritten (5→6 checks: new F2 certifies the foreclosure, new F6 the de-circularisation); `thm:forcing` restated in both papers with new `rem:defect-foreclosed`; abstracts, intro summaries, (I3)/(I4) input paragraphs and discussion paragraphs updated; every "forced by integrality" claim removed. Suite 410→411, **clean-room 411/411 SUITE: PASS**. Papers rebuild clean: extraction 26 pp, record 32 pp, 0 undefined. Package rebuilt, sha256 `ac42bb31…8659d551`. `REFEREE_RESPONSE.md` carries a self-reported erratum. |
| **SC249 consumer sweep** | **DONE.** New `rem:cosmo-starobinsky-scope` at the head of `sec:cosmo-topology` as the governing authority; the five live consumer sites (§cosmo-topology opener, the \(N=55\) fiducial, the "Falsifiable predictions" paragraph, the table caption, the "predictive content is exhausted" remark) all fenced. The last now states plainly that the framework currently makes *no* CMB-scale prediction, and that this is a gap rather than a null result. |
| **Input-ledger reconciliation** | **DONE.** The reader-guide list is now declared the single authoritative ledger, restructured into global/discrete/phenomenological. \(A^{\mathfrak m}=0\) removed from it — reconciled *as a theorem* (`thm:compact-reduction`, Killing-form signs; its only premise is the already-declared spectral-action YM ansatz), and the "not reconciled" note deleted. `rem:gen-stability` rescoped so its item (b) no longer reads as an independent derivation of the family count. Monolith rebuilds clean, **420 pp, 0 undefined**. |
| **\(P^{\rm cov}_{\rm GNS}\) reorganisation** | **DONE as analysis; monolith edits blocked on the D2 decision.** `interface_work/proof_round7/` — synthesis + `verify_round7.py` 10/10. Result below. |

### The round-7 result

Five premises → one. \(H_{\rm IM}\) dissolves (\(W\) is no longer the origin of
families), \(m=1\) dissolves into the premise, \(A_{\rm reg}\) becomes derived (it
*is* \(\mathcal E_p\)), \(G_{\rm ind}\) is demoted to a compatibility check — and
\(H_{\rm full}\), the complete-Clifford-module hypothesis that round 5 listed as its
first missing input, turns out to be a **theorem** on the homogeneous branch:

\[
H^*(S^3/T^*;\mathbb Z)=(\mathbb Z,0,\mathbb Z_3,\mathbb Z)
\ \Longrightarrow\
\operatorname{Br}(X)=\operatorname{Tors}H^3(X;\mathbb Z)=0,
\]

so the \(PU(16)\to U(16)\) obstruction \(W_3\) — a 16-torsion class in a
torsion-free group — vanishes and \(\mathcal A_+\) splits as \(\operatorname{End}(V)\).
The \(\mathbb Z_3\) lives in \(H^2\), not \(H^3\). Two loose ends turn out to be one:
the splitting is a torsor over \(\operatorname{Pic}=H^2=\mathbb Z_3\), so the residual
ambiguity in \(V_{16}\) is exactly the deck-character relabelling — i.e. the
charge-convention item of §2.5.

**Round 7 and the D2 decision are one decision.** The reorganisation is what makes RA
survivable (the count comes from the cover, not the sector triple); and it *requires*
RA, because under the current \(E_8\) text the link is \(S^3/2I\) with \(H_1=0\) and
\(P^{\rm cov}_{\rm GNS}\) has no cover to refer to.

### Queue items 2–4, executed

**Item 2 — the \(B\)-convention binary: CLOSED, unfavourably but harmlessly.**
`interface_work/proof_round7/verify_b_convention.py`, 6/6. Round 6 could not fix
\(s\) in \(B_{{\rm named},W}=s\,B_{W,\rm out}\) from the notation. It is fixed by
which *gluing formula* the manuscript uses: `thm:k3-index-localization` invokes
\(\operatorname{ind}(D_L)=\operatorname{ind}_{\rm APS}(W)+\operatorname{ind}_{\rm APS}(P)\)
with \(h=0\), and that splitting is exact only in the per-piece outward-normal
convention, where the two eta terms cancel; cap-oriented-everywhere it would fail by
\(-\eta(B_C)\) per sector. So \(s=+1\), the named APS half is the *orthogonal
complement* of the cone transmission half, and the round-6 conformal \((1,0)\)
theorem does **not** transfer to the named operator. Harmless under round 7: once the
count comes from the cover, only the *index* on \(W\) is load-bearing, and that is 3
in both realizations. What must not be claimed: exactly one *unperturbed* zero mode
per sector for the named operator. Nothing currently does.

**Items 3–4 — Majorana nondegeneracy and the cover identification.**
`verify_majorana_and_cover.py`, 14/14.
*Item 3:* the global quantifier is discharged — both texture coefficients carry zero
net deck charge, hence live on the trivial flat line, hence are constants on a
homogeneous deck-covariant vacuum, so *nowhere degenerate ⟺ nondegenerate at a
point*, i.e. two scalar conditions with \(\det=-(\text{off})^2(\text{diag})\). The
off-diagonal slot is the canonical \(J\)-pairing of a conjugate pair; the diagonal
slot is \(J\)-fixed and is exactly the declared activation condition.
*Item 4:* \(P^{\rm cov}_{\rm GNS}\) need not be assumed. "The family label is not a
gauged continuous symmetry" ⟹ \(K\) flat ⟹ a 3-dimensional rep of
\(T^*\cong SL(2,3)\). All nine \(\mathbf1\oplus\mathbf2\) candidates die by
nondegeneracy alone (the 2-dimensional irreducibles carry no invariant symmetric
form); the abelian ten reduce to the regular assignment; only the 3-dimensional
irreducible also survives, so the imported non-abelian exclusion is now needed for
**one candidate rather than a whole class**. Hence \(K=\mathcal E_p\) and the premise
becomes a theorem.

### Correction — one of this session's own repairs was wrong

The morning's D1 repair claimed Majorana nondegeneracy **alone** selects the regular
assignment. **False**, and false in the same way as D1 itself: it computed the rank
of the \(0/1\) *support mask* instead of the maximal rank of a matrix supported
there. They differ on exactly one assignment — the inert branch \(3\chi_0\), where
the selection rule is vacuous, the mask has rank 1, and a generic symmetric form has
rank 3.

Corrected, and now certified at SC336 7/7: reality forces \(s_M=0\)
(\(J\) sends charge \(s\) to \(-s\), and 2 is invertible mod 3); nondegeneracy leaves
the regular assignment *and* \(3\chi_0\); the inert branch is removed by a nonzero
**Dirac** form of a different deck charge, which cannot exist there because the deck
acts by a single character. This is round 4 §2 / round 5 Route A, as originally
stated. Both papers now carry a "why one form is not enough" remark, the referee
response carries the self-report, and the suite total is 412.

*Both defects had one shape: the computed quantity was not the claimed quantity — a
boundary term standing in for an index, a support mask standing in for a rank. Worth
a standing check whenever a certificate reduces a claim to a small matrix.*

### D2 decided: RA. Rounds 4–7 propagated.

**Author decision taken 2026-07-26: RA.** \(\Sigma\perp A_2\) withdrawn,
\(G_{\rm geom}\) with it, colour realised in the fibre/Wilson sector, K3 sector triple
demoted to a compatibility check. Applied to the monolith in the same pass.

| Change | Site |
|---|---|
| Period condition stops at \(\Sigma\perp E_6\); the contraction-type argument stated | `cor:derived-period-condition`, new `rem:E6-not-E8-contraction` |
| Both former escape options withdrawn, including "retain \(\Sigma\perp A_2\) as a named hypothesis" — which does not escape, since the collapse is forced regardless of interpretation | `rem:colour-period-sources` |
| Sector triple retained but rescoped; the 81+81 coset identity and the primitive-embedding dead end recorded | new `rem:period-selection-rescoped` |
| **New subsection: families from the physical cover** — \(H_{\rm full}\) as a theorem via \(\mathrm{Br}(X)=0\); common-\(K\); the cover coefficient; the two-form forcing theorem; the two traps; the 3-dim-irrep residual; charge conventions; scope | new `sec:cover-family` (`prop:Hfull`, `thm:cover-family`, `thm:two-form-forcing`, `rem:two-form-traps`, `rem:three-dim-irrep-residual`, `rem:family-charge-conventions`, `rem:cover-route-scope`) |
| **New subsection: what the auxiliary APS layer does and does not give** — actual kernels not supplied and not needed; \(s=+1\) adjudication and its consequence; spectator vs twisted indices; Majorana nondegeneracy reduced to a point condition | new `sec:aps-layer-status` |
| Input ledger: family-sector entry added, four old entries removed, \(H_{\rm full}\) noted as a theorem | `sec:reader-guide` |
| Abstract, "why three generations", residual-set statements, index-bridge summary | five high-visibility sites |

**The downstream sweep — executed as its own pass.** All ~100 occurrences of
\(A_{\rm reg}\), \(G_{\rm ind}\) and \(G_{\rm geom}\) were swept, in batches with a
rebuild between each:

| Batch | Content |
|---|---|
| Premise taxonomy | `rem:bridge-irreducible` entries (i)/(iii) and its net bracket; the internal-selection-arc opener; the CW-census locus-carrier status |
| \(A_{\rm reg}\) cluster | `def:regular-family-premise` restated with a Status paragraph (derived twice, and from the other side); `thm:regular-z3-k3`'s closing clause recast as a compatibility statement |
| Front matter + early sections | 12 sites: abstract, scope entries, carrier-conditional theorem citations, ADE-closure rigour brackets |
| Contiguous symbol pair | 26 substitutions of `$A_{\rm reg}/G_{\rm ind}$` → "the regular-family identification (now derived, Theorem…)", each spot-checked in rendered context |
| Long tail | 17 individually rewritten sites, including the two genuinely load-bearing ones: the Hosotani closure's "if \(A_{\rm reg}\) and \(G_{\rm ind}\) identify \(N_{\rm ind}\) with \(n_{16}\)", and the flavour-sector circularity warning — which now records that the circularity is *avoided* rather than tolerated, since \(A_{\rm reg}\) is obtained without any regular-branch calculation |

Four occurrences remain and are correct: the heading and defining equation of the
withdrawn carrier \(G_{\rm geom}\) (it must still be *named* in order to be withdrawn),
and the list in `rem:cover-route-scope` of the four premises replaced.

`rem:RA-status` was updated to match: it no longer says the downstream text was left
alone, and now states that the reader should not encounter the old phrasing.

Monolith: **428 pp, 0 undefined, no errors, braces balanced.** Backups:
`…bak_20260726_pre_RA.tex` (pre-decision) and `…bak_20260726_pre_sweep.tex`
(post-decision, pre-sweep).
3. **\(\kappa Y_\nu\ne0\)** (§2.4): now doubly load-bearing, since the corrected
   SC336 consumes a nonzero Dirac form as its second criterion.
4. **The 3-dimensional irreducible — checked, and it is NOT covered.** The imported
   exclusion is `thm:clifford-factorisation` (monolith `:24071`), which constrains
   *gauge* holonomy \(\rho:\Gamma\to SU(4)\times SU(2)_L\times SU(2)_R\) with
   Standard-Model commutant, and forces it through \(\mathbb Z_3\). That says nothing
   directly about a *family* coefficient carrying the 3-dimensional irreducible of
   \(T^*\) (which factors through \(A_4\), not through \(T^*/Q_8\)). The candidate
   *is* excluded by the character branch of (I4) — generations sit on deck characters
   — but not independently of it. Both papers now say so explicitly rather than
   claiming the import covers it. **Open sub-item:** an (I4)-independent exclusion, or
   an explicit extension of the scan to the family sector.
5. The remaining ~35 items of the 2026-07-16 ledger.

## 7. Assessment

The defensible claim is unchanged and is strong: *the metric bundle canonically selects
much of the Standard Model's representation and discrete architecture, severely
constrains viable Lorentzian EFT completions, and isolates a small boundary sector in
which the remaining generation, vacuum and flavour data must reside.*

What this audit changes:

- One shipped theorem needs a correction that makes it stronger (D1).
- One geometric commitment needs a decision that may be cheap (D2, route R1) but is
  currently load-bearing in two incompatible directions.
- The family-side premise count can drop from two to one for free (§2.2).
- The cokernel problem's analysis is essentially done; what is left is geometric
  selection and a sign convention.
- The manuscript's integrity backlog, not its mathematics, is now the binding constraint
  on publication.

The flavour sector remains the honest hard limit: three declared benchmarks failed, and
no parameter-free route survives. That should be stated as a result, not deferred.
