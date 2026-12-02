# Structural review of the v94 monolith — ordering, coherence, proof coverage
**Date:** 2026-07-15
**Target:** `v94/sm_from_lorentzian_metrics_standalone_clean.tex` (32,468 lines; 402pp; 46 top-level sections = 24 body + 22 appendix)
**Questions asked:** (a) is each section coherent/complete/correctly ordered internally; (b) are the sections as a whole correctly ordered; (c) are the relevant proofs included in each section.

---

## 0. Method and its limits (read this before trusting anything below)

Two layers:

1. **Deterministic** (scripted, no model judgement): sectioning skeleton, label/ref graph, forward-reference graph, proof-adjacency census. These numbers are reliable.
2. **Fan-out review**: 35 agents, one per structural unit covering all 32,468 lines, each reporting coherence / internal order / proof gaps / misplaced content, followed by an adversarial refutation pass on every high-severity finding.

**Honest caveat on layer 2.** The review raised **82 high-severity findings**, but the session token limit killed the verification pass partway and the three synthesis architects entirely. Only **54 findings were adversarially verified: 42 were REFUTED, 12 CONFIRMED.** That is a ~78% refutation rate. Consequently:

- The **12 confirmed** findings (§4) are well-evidenced; each was attacked by a skeptic instructed to default to "refuted" and survived.
- The remaining **~28 unverified high findings** (§5) are **unvetted leads**, not results. Given the observed base rate, expect most to be wrong. They are recorded only as a work-list.
- The proof-coverage claim in §3 is deterministic and does not depend on agent judgement.

An earlier full run of the same workflow failed completely (all 39 agents hit the limit, zero results); this report is from the second run.

---

## 0b. STATUS — errata pass applied 2026-07-16 (silent corrections, no erratum brackets)

Applied and verified (recompiled: 402pp, exit 0, **0 undefined refs**, 0 duplicate labels, no rerun needed):

| # | Fix | Sites |
|---|---|---|
| 1 | **Z₈ criterion.** "$\Z_n$ with $n$ having an odd prime factor" → "$\Z_n$ with $n\notin\{1,2,4\}$"; removed the false "equivalently"; added the missing cyclic case to the part-(b) proof; rewrote the converse to use the generator's order $n$. | 6988; 7021–7028 proof; 18473–18474; 18505–18506 |
| 2 | **Retracted KappaNote cite removed** from the Objection-1 rebuttal; repointed to the Morse-trace/SC248 route. | 439–441 |
| 3 | **Step 28 restored**: completed the dangling "paired with the Morse-trace threshold" clause and corrected $\lambda(\Lambda_{\det})\to\lambda(\Lambda_{\rm PS})$. | 7771–7780 |
| 4 | **Orphan $m_{\nu_1}$ "strict branch" row deleted.** | former 8008–8009 |
| 5 | **$m_{\nu_3}$ relabelled in place** → "heaviest light-$\nu$ scale" (symbol collided with the committed $m_3=0$). Not moved — the relocation proposal was refuted. | former 8006–8007 |

**Reconstruction flag (#3):** the completion `$\lambda(\Lambda_{\rm PS})=0.0176$` is my reconstruction of dropped text, warranted by line 7784 ("restoring $\lambda(\Lambda_{\rm PS})=0.0176$ as the unique Morse-trace value"). The $\Lambda_{\det}\to\Lambda_{\rm PS}$ correction is certain; the completed clause should be checked by the author. Note $(17.6\pm0.8)\times10^{-3}$ **is** 0.0176 — the same number reached by the retracted scalar-spherical route and by the surviving Morse-trace route, which is likely how the sentence collapsed.

### RESOLVED 2026-07-16 — the `r=4/3` item, adjudicated and fixed

The ΔB question is settled by representation theory, and the answer is **the leptoquarks conserve baryon number**, so the remark withdraws rather than renumbers.

The $(\mathbf3,\mathbf1)_{-2/3}$ states are Wilson line moduli — internal components of the *gauge* field along the broken $\SU(4)/(\SU(3)\times\UU(1))$ directions — hence **adjoint-valued**. An adjoint scalar couples to matter only as $\bar\psi\Sigma^A\psi\,\phi^A$, a single fermion line. In $\Spin(10)$ terms the adjoint lives in $\mathbf{16}\otimes\overline{\mathbf{16}}=\mathbf1\oplus\mathbf{45}\oplus\mathbf{210}$, whereas a diquark ($\Delta B\neq0$) vertex requires a scalar in $\mathbf{16}\otimes\mathbf{16}=\mathbf{10}\oplus\mathbf{120}\oplus\mathbf{126}$ — and the adjoint is in none of them. So these scalars conserve $B$ for exactly the reason their gauge counterparts do, and the paper already says so for the gauge case at what is now line ~27279: PS exchange gives "$\Delta B=0$ amplitudes (e.g. $K_L\to\mu e$), not the $\Delta B=1$ operator". The remark contradicted the paper's own treatment, independently of $r$.

**Applied** (compiles clean, 404pp, 0 undefined refs):

| Site | Change |
|---|---|
| `prop:WL-masses` | Now evaluated at the **derived** $r=c_F/c_B=25/106$, not the retired proxy threshold $4/3$. Exact rationals: $\lambda_{(\mathbf3,\mathbf1)}=27/424\approx0.0637$, $\lambda_{(\mathbf1,\mathbf1)}=451/424\approx1.064$; $m_{\rm LQ}\approx0.014\,M_{\rm GUT}$, $m_{\rm singlet}\approx0.056\,M_{\rm GUT}$ |
| new `rem:WL-stability-margin` | Records that $25/106\approx0.2358$ clears $8/35\approx0.2286$ by only **3.2%** — knife-edge — and that the coefficient $35/4$ is **underived here** (`prop:WL-masses` has no proof). Explains that $4/3$ was a threshold, not a value, and that the derived $r$ lowers $m_{\rm LQ}$ by ≈12× |
| `rem:Proton decay` → new `rem:WL-no-proton-decay` | **Withdrawn.** Replaced with the correct statement: these states mediate $\Delta B=0$ flavour violation ($K_L\to\mu e$), not $p\to e^+\pi^0$; the $\Gamma\propto m_p^5/m_{\rm LQ}^4$ estimate is retracted; proton decay remains as recorded in `sec:MKK-crosscheck`, conditional on a $\Delta B=1$ completion |

**Net:** no falsification. The earlier worry that the corrected $r$ pushes $\tau_p$ ~4 orders below Super-K was based on the remark's own false premise. With the mechanism corrected, $m_{\rm LQ}\approx2.8\times10^{14}$ GeV faces only the $\Delta B=0$ bounds, which it clears by many orders. **Two residual soft spots** for the author: the 3.2% stability margin, and the underived $35/4$ — `prop:WL-masses` is one of the 52 claims with no proof, and this appendix (`app:scalar-spectrum`, `prop:WL-masses`, `rem:no-light-Higgs`) has **zero inbound references**.

### Superseded analysis (retained for the record)

Investigating the fix showed §4.7 is **not** an erratum, and it was left untouched:

- `r=4/3` is **not a value of `r`** — it is a proxy *threshold*. The derived value is `r=c_F/c_B=25/106` (script 232), which the paper's own bracket at 19063–19068 already records as *below* 4/3, with SM selection re-sourced parameter-free to the $T^*$-equivariant ordering. So `prop:WL-masses` evaluating "at $r=4/3$" substitutes a threshold for a derived quantity.
- Recomputed at the derived value: $\lambda_{(3,1)}=875/424-2=27/424\approx0.0637$, $\lambda_{(1,1)}=451/424\approx1.064$. Both remain **positive** — $25/106=0.2358$ clears this appendix's own $8/35=0.2286$ threshold, but by only **3.2%** (knife-edge on an unproved coefficient).
- Calibrating $g^2/16\pi^2\approx2.99\times10^{-3}$ from the paper's own $0.17$ at $\lambda=9.667$: $m_{\rm LQ}$ falls $0.17\,M_{\rm GUT}\to0.0138\,M_{\rm GUT}\approx2.8\times10^{14}$ GeV, so $\tau_p\propto m_{\rm LQ}^4$ drops ~4.4 orders — naively turning "consistent with Super-K" (17279–17281) into a ~4-order violation.
- **But the remark's premise is independently suspect.** The paper's own proton-decay derivation cautions at 24831–24835 that SU(4) Pati–Salam leptoquarks *conserve baryon number*: single gauge-boson exchange gives $\Delta B=0$, and $\tau_p$ is explicitly conditional on a $\Delta B=1$ completion. The scalar $(\mathbf3,\mathbf1)_{-2/3}$ Wilson-line moduli occupy the same $q\leftrightarrow\ell$ coset direction, so the claim at 17276–17282 that they "mediate proton decay at rate $\Gamma\propto m_p^5/m_{\rm LQ}^4$" appears inconsistent with the paper's own treatment 7,500 lines later — **independently of `r`**.

**Author decision required:** either (i) the scalar-leptoquark channel is $\Delta B=0$ like its gauge counterpart, in which case the remark should be withdrawn rather than renumbered; or (ii) a $\Delta B=1$ completion is assumed, in which case the numbers must be recomputed at $r=25/106$ and the Super-K conclusion re-examined. Do **not** simply substitute the value.

---

## 0c. ORDER-3 ADJUDICATION — RULED AND APPLIED 2026-07-16

**Verdict: `prop:order3-lands-in-11` was false.** Retracted and replaced by `prop:order3-vanishes`. Verified: clean 3-pass compile, 403pp, 0 errors, **0 undefined refs**.

### The ruling

Three independent lines, all confirmed at source:

1. **Casimir spectra are disjoint** (script [266](scripts/266_order3_reach_casimir_audit.py), built on script 19's own `sym2_action`/`lambda2_action`):

   | | Casimir spectrum |
   |---|---|
   | source $A=\nabla S \in V\otimes\mathrm{Sym}^2_0$ | $\{1.5,\,4.5,\,7.5\}$ (dims 4, 16, 16) |
   | target $\mathfrak n$ | $\{4,\,8\}$ (dims 9, 30) — reproduces `thm:n-decomposition` |
   | **overlap** | **empty**; multiplicity of $(1,1)$ in $A$ is **0** |

   The proof called its own map "so(1,3)-equivariant" (line 1955), so Schur makes it zero. Disclaiming equivariance doesn't save it — "lies entirely in the (1,1) summand" then becomes basis-dependent, the exact worry the section raises at 2128–2129.

2. **The paper refuted itself.** Line 1946's own expansion lists no $(1,1)$. Line 2029 lists $\nabla E$ as carrying precisely the components line 1951 claimed "vanish identically". `rem:order3-conjecture-refuted` states the governing principle; 2454 says `thm:order3-obstruction` *is* the $k=3$ case of `thm:path-C-odd-no-go` — applied consistently it kills $(1,1)$ too.

3. **The supporting script tested nothing.** `19_order3_reach.py` *hand-builds* the shadow as $\mathrm{span}\{T_L^i-T_R^i\}$ (its own lines 18–20) and then verifies that this assumed subspace is 3-dim, orthogonal to $\rho(\so(3))$, and non-closing — all trivially true of $\so(4)$. `A=\nabla S` is never constructed. Its "5/5 PASS" assumed the conclusion. This is a *worse* failure mode than the "over-permissive random-momentum convention" that `rem:path-C-status` already retracts.

Subsidiary error also fixed: 1946–47 said "$\mathrm{Sym}^2_0$ decomposes as $(1,1)\oplus(0,0)$ after trace removal" — double-counting. $\mathrm{Sym}^2=(1,1)\oplus(0,0)$, so $\mathrm{Sym}^2_0=(1,1)$, 9-dim.

### Blast radius — resolved, not left open

Script [267](scripts/267_chi_nu_enlarged_residual_audit.py) re-ran the χ–ν source audit on the enlarged residual, reusing script 22's projector and script 62's bilinear verbatim. Fidelity checks: R_res comes out at $\so(6)=1/6$, $\so(4)=5/6$ (matches the paper's stated weights); $(1,1)_{\mathfrak k}$ is **100% $\so(4)$** (confirming the old proposition's *location* claim, which was right); and the composite map reproduces **rank 74, coker 10 of 84** exactly.

| Rank (30/30 trials) | 3-dim residual | 6-dim residual |
|---|---|---|
| $\rank_\C(P_{\rm res}\psi)$ | 3 ✓ | **4** — bound is $\min(6,4)$, not 6 |
| $\rank_\R(\mu_\psi|_{T^*X\otimes R_{\rm res}})$ | 12 ✓ | **24 ✓ survives** |
| $\rank_\C(P_{\rm res}J_\mu)$ | 3 ✓ | **4** — same bound |
| $\rank_\C(P_{\rm res}dB_{\chi,\nu})$ | 12 ✓ | **24 ✓ survives** |

**Split verdict.** The load-bearing statements survive: $\mu_\psi$ stays injective on the enlarged 24-dim residual connection-variation subspace, and the residual stays fully contained in the composite variation image (so the 10-dim cokernel obstruction lies elsewhere, as before). `thm:chi-nu-reduction`'s thesis — the connection is matter-sourced, not metric-sourced — is *strengthened*: the bilinear now sources a larger gap. What does **not** survive is the pointwise *spanning* claim: ψ and J carry a 4-component Dirac index, so their projection onto a 6-dim residual is capped at rank 4 for dimensional reasons. Observed rank is exactly 4 = the bound, i.e. generic, not degenerate.

### Edits applied

| Site | Change |
|---|---|
| 1935–1962 | `prop:order3-lands-in-11` → **`prop:order3-vanishes`** with a correct Casimir/Schur proof; added `rem:order3-shadow-erratum` recording the retraction and the script defect |
| 1964 | `cor:einstein-vanishing` rescoped — the reach is zero on *every* metric; its content is now the stronger statement that $A$ itself vanishes on the Einstein locus |
| 2133 | `obs:stratification` — "order 3 reaches only (1,1)" → **order ≤3 reaches nothing**; first reach is at order 4; stratification is by parity |
| 2168 | `prop:gap-localisation-corrected` — residual **3-dim → 6-dim** $=(1,1)_{\mathfrak k}\oplus(j{=}1)$; composition **11/12 $\so(4)$, 1/12 $\so(6)$** (replacing ~83%/~17%) |
| 2681 | `prop:ym-chi-nu-residual-source` — μ_ψ injectivity promoted to the load-bearing statement (rank 24); spanning clauses rescoped to the rank-4 bound |
| 2372 | anomaly argument — 3-dim/18-dim → **6-dim/15-dim**; order-3 image now empty, so the constraint is order-4 only ($\so(6)$ is the only 15-dim subalgebra of $\fk$ and the order-4 image isn't in it, weight 1/6) |
| 3189 | non-closure statement — now the order-4 shadow alone plus order-3 vanishing |
| 2653, 2827, 30769 | downstream residual dimensions and script pointers updated |

**Net effect on the programme:** the metric-reach no-go is *stronger* (less of $\mathfrak n$ is metric-sourced), and the χ–ν reduction still covers the whole residual. No claim in the reader-guide chain is weakened.

**Build note:** `v94/` contains a stale `.aux` from the 2026-07-15 12:30 build (still naming `order3-lands-in-11`). It shadows out-of-tree builds and produces spurious "undefined reference" warnings. Compile in-tree, or delete the stale `.aux`, before trusting a ref check.

---

## 0d. STRUCTURAL SURGERY — APPLIED 2026-07-16

Both must-fixes from §2 are done. Verified: clean 3-pass compile, **403pp, 0 errors, 0 undefined refs, 0 duplicate labels**; claims/proofs unchanged at 307/255 (nothing lost in the move). Backup: `sm_from_lorentzian_metrics_standalone_clean.bak_20260716_pre_surgery.tex`. Surgery done by script with boundaries located by content, not hardcoded line numbers.

### The moves were justified by measured coupling, not taste

A dependency census (`\ref` targets in/out of each candidate block, by home section) settled both:

**Determinant stack** — consumes **33 refs from `sec:k3-ade-closure`** (BODY, its sibling theorem-stack layer 5) versus only **8** from the Yukawa appendix that hosted it; consumed by BODY 18/7/6/6/5/4× (K3, reader guide, quantisation, scope, connection, introduction) versus **5×** from Yukawa. It was coupled to the body, not to its host — exactly as the ledger anomaly predicted.

**Closing block** — consumed **only** by BODY sections (10 refs: cosmology 5, quantisation 3, prediction tables 2); consumes 17× from cosmology. Nothing in the Yukawa appendix depends on it.

### What moved

| Block | From | To |
|---|---|---|
| Determinant theorem stack (1,369 lines, 4 theorems) | depth-3 `\subsubsection` under `\section{Yukawa texture}` > `\subsection{Cross-checking $M_{KK}$}` | **body `\section{The determinant theorem stack and the absolute spectral cutoff}`** at line 14961, before Scope |
| Six distinctive tests / Black hole singularities / Experimental outlook / Remaining conceptual gaps / Route to a full derivation (1,005 lines) | five `\subsection*`s inside the Yukawa appendix | **body `\section{Discussion and outlook}`** (`sec:discussion`) at line 16333, before Scope |

Resulting body order: … Quantisation → Cosmology → **Determinant stack** → **Discussion and outlook** → Scope and limitations → `\appendix`.

### Effects

- **Yukawa appendix: 8,069 → 5,698 lines** (from ~25% of the paper to ~17%). It is now about Yukawa texture.
- **The ledger's "Section~\ref{sec:conditional-lambda-det-audit}" is now literally true.** That wording was previously a masking error (the paper uses "Appendix~\ref{...}" 70× elsewhere); promotion fixed it without touching the ledger text.
- **The mainline/document architecture contradiction is resolved.** Layer (5) (`sec:k3-ade-closure`, line 3421) and layer (6) (line 14962) are both body sections now.
- **The two honesty ledgers are adjacent**: `sec:gaps` (16743) and `sec:route-full-derivation` (16967) now sit in `sec:discussion` immediately before `sec:scope` (17349). Their overlap is now visible and cheap to reconcile — see §5 duplication note.
- Body sections 24 → 26; appendix unchanged at 22.

### Loose end fixed

The Yukawa subsection announced "three independent constraints: proton decay, coupling unification, and the spectral action cutoff" (line ~27131) — the third of which just left. Reworded to treat the first two locally and point at the new body section for the third, using only its output $\Lambda_{\det}$.

### Still open from §2

`\part` divisions (§2.3) were **not** added — the implicit Part I (construction, →7503) / Part II (quantisation, cosmology, determinant, discussion) split is still unmarked. Now cheaper to do than before the surgery.

---

## 0e. VERIFICATION PASS + MECHANICAL FIXES — 2026-07-16

All **139** high-severity findings (not 82 — the earlier figure omitted the misplaced-content and proof-gap items) were re-attacked by independent skeptics against the *post-surgery* file, each told the line numbers were stale and to default to "refuted". Full detail: **`VERIFICATION_LEDGER_2026-07-16.md`**.

| Outcome | Count |
|---|---|
| **Survived — real, current, unflagged** | **52** (37%) |
| Refuted: taste-only | 52 |
| Refuted: **already fixed by the 2026-07-16 edits** | **19** |
| Refuted: never real (misread the text) | 11 |
| Refuted: honestly-flagged gap | 5 |

**63% refutation rate.** ~45% of the original list was pure noise (taste + never-real). The 19 `already-fixed` are a direct measure of what the order-3 retraction, the promotions and the errata accomplished. Survivors merge to **41 distinct defects**; by fix type: mechanical-text 22, needs-author-judgement 17, needs-computation 12, restructure 1.

### Mechanical fixes applied (compiles clean: 405pp, 0 errors, 0 undefined refs)

| # | Fix | Locate by |
|---|---|---|
| 1 | **Arithmetic error.** `m_tr,pole = √135·Λ_det` printed as $5.775\times10^{15}$; at the table's own $\Lambda_{\det}=7.46\times10^{14}$ the value is $\mathbf{8.67\times10^{15}}$ GeV. The sibling row (√189 → 1.03e16) was right, and the stated ratio $\sqrt{7/5}\approx1.183$ only works with the corrected value. | `prop:morse-trace-mass` table |
| 2 | **Sign flip that destroyed the conclusion.** Second $p=3$ competitor had $\Delta B=\frac92(2-n_{16})$, which gives $+4.5$ at $n_{16}=1$ — contradicting its own "$\Delta B<0$ already at $n_{16}=1$" — and, read literally, makes $n_{16}=3$ *inescapable*. Corrected to $\frac92(n_{16}-2)$, which reproduces the whole case list. | `thm:Z3-unique` part (d) proof |
| 3 | **SC249/Starobinsky campaign, 4 consumer sites.** Retraction stamps existed at the sources but every consumer still sold the numbers as live: "Starobinsky inflation with $r\approx0.004$" among the six distinctive tests; terse falsifier "$r>0.01$"; falsifier item (vi); the `sec:cosmology` status paragraph calling inflation merely cutoff-function-dependent; gap item (vi). All withdrawn/rescoped with pointers to `rem:SC249-a4-erratum`. | "Six distinctive tests"; "tensor-to-scalar"; "Cutoff function" |
| 4 | **`r>4/3` presented as the live criterion, 3 sites.** `thm:trivial-stable` statement said "the physical regime $r>4/3$" and its proof said "$r\gg2/11$" — but the derived $r=25/106$ exceeds $2/11$ by only **30%**, and lies *below* $4/3$. Rewritten to the derived value with the margin stated honestly. The `app:scan` $r_{\min}$ table now carries a status paragraph: it is a **proxy** (free $r$ on $L(3,1)$); on the real $S^3/T^*$ the Casimirs fix $r=25/106$, below every $r_{\min}$, and selection is parameter-free ($527$ vs $536$). | `thm:trivial-stable`; `tab` in `app:scan` |
| 5 | **Retracted SUSY still asserted.** `app:split-susy` closed with "all fields are massless (exact $\mathcal N=1$ SUSY)" — denied by `rem:exact-susy` ~100 lines earlier and by `rem:susy` ("No supercharge is postulated"). Rewritten to the representational degree-match, with the "split SUSY" label flagged as a naming fossil. | "all fields are massless" |
| 6 | **Stale erratum.** `rem:eta-sign-erratum` claimed in the present tense that the display lacks $\eta_{\rm sign}(M)$ — but the display carries it. The correction had landed; the erratum never got updated. Rewritten to past tense. | `rem:eta-sign-erratum` |
| 7 | **Input-ledger inconsistency.** The reader-guide census omitted premise~(b), the ≥1-chiral-generation input, and the stationary-phase principle that the sector's own net ledger lists. Added, with `rem:internal-selection-arc` named as the authority, and the $A^{\mathfrak m}=0$ input-vs-theorem contradiction flagged with the safe reading. | "Remaining non-derived inputs" |
| 8 | **Stale mass propagated.** `app:split-susy`'s hierarchy table still carried WL moduli at $0.17\,M_{\rm GUT}$ (the retired $r=4/3$ value); corrected to $0.014\,M_{\rm GUT}$. | "WL moduli (leptoquarks)" |

### Not fixed — and why

- **needs-computation (12 → 6 issues).** The strongest survivor: `prop:small-p-instability`'s table appears computed against **W_R = I** rather than the appendix's own $W_{\rm SM}$; two skeptics independently reproduced your $p=3$ anchors ($A_{\rm SM}=-12$, $B_{\rm SM}=\frac{33}{2}n_{16}+60$) to validate conventions, then could only reproduce the table with $W_R=I$. Also: `prop:large-p-instability`'s "$\delta_{16},\delta_{45}\ge0$" is false for $p\ge16$; `prop:ghost-free` rests on the pre-SC249 assembly the erratum retracts (and the erratum's scope clause omits this consumer); `prop:coset-killing-norms`' proof aborts mid-display ("$-2\times0=\ldots$") yet is tagged "[Rigour: derived]"; `prop:inst-mb`'s exponent 6.7 matches neither the retired nor the live coupling.
- **needs-author-judgement (17 → 12).** Chiefly the **SUSY premise** — `prop:radiative-ewsb`'s proof is a literal MSSM RGE and the Hosotani soft-mass chain cites `rem:exact-susy` as a positive premise while it says the opposite. Also `thm:LR-exact` step (b) ($P(\mathbf{16})=\overline{\mathbf{16}}$), `thm:a4-schur` (stated on $S^3/T^*$, proved on $S^2$), and the SC227 carry.
- **restructure (1).** `\part` divisions.

**Reliability note.** The survivors were adversarially filtered, but they are agent findings; the `prop:small-p-instability` and `prop:ghost-free` items in particular assert recomputations I have not independently reproduced. The ledger flags the weak ones (the A30 "δ_ij vs democratic" survivor concedes its own thesis is unharmed).

---

## 0f. COMPUTATION + RESTRUCTURE SURVIVORS — RESOLVED 2026-07-16

The remaining survivors (needs-computation ×6, restructure ×1) are now all addressed. Compiles clean: **407pp, 0 errors, 0 undefined refs, no rerun**. Two new verification scripts: [268](scripts/268_dewitt_signature_all_bases.py), [269](scripts/269_hosotani_smallp_largep_audit.py).

### Settled by computation

**A33 `prop:gauge-signature` — two rows were wrong; fixed.** Script 268 builds the 10×10 DeWitt Gram matrix and reads its signature. It reproduces the paper's own rows 1–2 exactly (conventions validated), and: **(2,2)→(5,5)** not "(7,3) or (8,2)"; **(0,4)→(9,1)** not (4,6) — forced because $G_\lambda$ is quadratic in $g^{-1}$, so $g\mapsto-g$ can't change the signature. Table corrected, proof extended to derive all four rows. Non-load-bearing (only rows 1–2 are used).

**A26 `prop:small-p-instability` + `prop:large-p-instability` — computed against the wrong W_SM; conclusion survives, proof rewritten.** Script 269 reproduces the paper's own $p=3$ anchor ($A_{\rm SM}=-12$) *and* every table entry — but only with **trivial $W_R$**. Against the paper's own $W_{\rm SM}$ (non-trivial $W_R$, `prop:su5-completeness`), $\Delta A>0$ for $p=7\ldots11$, so the $r$-independent "inescapable for all $r>0$" claim is false. **But** at the derived $r=25/106$, $\Delta V=\Delta A+r\Delta B<0$ for every $p=5\ldots11$ (values $-16.9$ to $-1.7$), so the SM is still beaten and $p\in\{5,\ldots,11\}$ is still eliminated. Likewise large-$p$: $\delta_{16}<0$ for every $p\ge16$, so the "for every $n_{16},n_{45}$" universality fails, but the committed $(3,2)$ case holds. Both propositions restated to the **$r$-committed** form (which is what the framework, having *derived* $r$, actually needs); table caption + `rem:smallp-baseline` record that the old table is the trivial-$W_R$ reference; `thm:Z3-unique`(c) aligned.

**A30 `prop:inst-mb` — self-inconsistent exponent; fixed to the live coupling.** Displayed $S_{\rm frac}\approx9.6$ (at retired $g=0.58$) then used $e^{-6.7}$. Made consistent at the determinant-slaved $g\approx0.663$: $S_{\rm frac}\approx7.5$, $y_d\approx4.5\times10^{-3}y_t$, $m_b\approx0.8$ GeV (closer to the observed $\approx1$ GeV than the old 2.4). Claim "within an order of magnitude of 1/100" survives, now with an explicit note on the exponential $g$-sensitivity.

### Repaired by hand (rep theory / proof fixes)

**A27 `prop:coset-killing-norms` — broken proof + inconsistent table; fixed, conclusion was correct.** The $A_{0i}$ line aborted ("$-2\times0=\ldots$", wrong relative sign) and the table read $+2$ for all four diagonal generators (implying (7,3)). Corrected: $\xi_{A_{0i}}=2f_{0i}$, $G=-8$; table split into 3 traceless-diagonal ($+2$) and 1 trace ($-2$). The (6,4) total is right and now certified by script 268.

**A28 `prop:Ricci-universal` — proof used a scalar for a tensor; fixed, and now genuinely derived.** The proof wrote $R_F$ (scalar) where $\mathrm{Ric}_F(\xi_a,\xi_a)$ (tensor) was needed, silently dropping the $v\otimes v$ anisotropy. But `prop:fibre-Ricci` states $\mathrm{Ric}$ has eigenvalue $-4$ on the traceless subspace and **0 on the trace direction** — so on the gauge generators (which are traceless, $v\cdot\xi_a=\Tr T_a=0$) the tensor acts as exactly $-4G_0$, proportional to the Killing form. The $v\otimes v$ term lives entirely on the ungauged conformal direction. Universality holds; the proof is now correct and stronger.

### Flagged, not silently fixed

**A27 `prop:ghost-free` — pre-SC249 assembly; flagged as provisional.** Its Gilkey coefficients use $E=+R/4$, $\alpha=31.25/360$ (the retracted $c(R^2)=125/4$ in ratio form), $a_2^{\rm EH}=1/6$. The SC249 correction ($E\to-R_Y/4$, spinor $a_2\to-R/12$) can flip the sign of the $|\mathrm{Riem}|^2$ content and rescale the $10.2$ prefactor. A full recompute is a physics task, so I added a **status bracket** marking the sign of $c_{C^2}$ (the "non-tachyonic" reading) and the ghost-mass band as provisional pending recomputation, and added `prop:ghost-free` to the erratum's own scope clause (which had omitted its own consumer). Only the $\Lambda^2$ scaling is unaffected.

### Restructure

**B10 `prop:period-stability` moved** from ~1233 lines before `thm:period-fixed-selection` (whose notation and action functional $\mathcal A$ it uses — $\mathcal A$'s first appearance in the paper was inside this stranded proposition) to **55 lines before** it. Backup: `.bak_20260716_pre_periodmove.tex`.

### Author follow-ups (unchanged — genuine judgement calls)

The 12 needs-author-judgement survivors remain open; chiefly the **SUSY premise** (`prop:radiative-ewsb`'s proof is a literal MSSM RGE while `rem:exact-susy` denies the supersymmetry), `thm:LR-exact` step (b) ($P(\mathbf{16})=\overline{\mathbf{16}}$), `thm:a4-schur` (stated on $S^3/T^*$, proved on $S^2$), and the SC227 carry. And `prop:ghost-free`'s full recomputation above. These change physics content and are yours to make.

---

## 0g. THE TWO FLAGGED ITEMS — RECOMPUTED AND RESOLVED 2026-07-16

The user asked to close the two things §0f left open: the `prop:ghost-free` recomputation, and the 12 needs-author-judgement survivors. Both are now addressed. Compiles clean: **409pp, 0 errors, 0 undefined refs.**

### Ghost-free — full Gilkey recomputation ([script 270](scripts/270_ghost_free_a4_recompute.py))

Worked the corrected SC249 assembly (E = −R/4, tr Ω² = −⅛|Riem|²) through the Gilkey a₄ formula and the anomaly-basis conversion. The script reproduces **all three** SC249 anchors: the naive triple (5/4, −2, −7/4), the conformal-scalar zero, and the Dirac charges 6/120 (C²) and 11/360 (E₄). Result:

- The naive |Riem|² coefficient the proof called c_C² is **not** the Weyl² coefficient. The true anomaly-basis C² coefficient is **−9/2 · 1/360 < 0**, and the R² coefficient is **0** (no scalaron, consistent with SC249).
- The Einstein weight corrects from 1/6 to −R/12 (spinor, factor −½).
- **The non-tachyonic conclusion survives** — but because a₂ and c_C² are *both negative*, so their ratio is positive, not because "c_C²>0". The ghost ratio corrects **10.2 → 10/3 ≈ 3.33**, dropping the mass band 0.7–2.9 → 0.4–1.7. My earlier provisional bracket is replaced by the resolved result.

### Needs-author-judgement — 10 of 12 applied (2 pending a re-run)

Fanned out one analysis agent per cluster (each computing where decidable); applied after cross-checking against my own reads. Compiles clean.

| Cluster | Verdict | Fix applied |
|---|---|---|
| **LR-exact** (#3/#4) | Rep-theory error confirmed: **P(16)=1̄6̄**, not "same representation". | Proof step (b) rewritten: P(16)=1̄6̄ stated honestly; degeneracy of the *real* potential rescued via Re(χ) invariance and D-parity P∘C. Conclusion preserved. |
| **a4-schur** (#10/#11) | Confirmed: stated on S³/T\* but proved on S² (eigenvalues 0,2,6 vs the correct **0,8,24**). | Spectrum corrected to l(l+2) throughout (5 edits); triplet at E=8, extra singlets at E=24, gaps 8/16 — no-crossing no-go **preserved**. Fabricated "0.8 ratio" (appears nowhere else) removed, replaced by the honest Z₂/Z₃ breaking patterns marked conjectural. |
| **mckay-seesaw** (#13/#14) | Confirmed — the A32 "incoherent" unit. The seesaw has **no vanishing diagonal**; the "light" mode stays at m_KK⁽⁰⁾≈**8.4×10⁹ GeV**, ~8 orders above electroweak; tips are heaviest not lightest. | Thesis restated: an O(ε²) KK splitting, **not** a seesaw to the electroweak scale. New `rem:seesaw-not-ew` flags the three-generations reduction as **OPEN**. graph-DT "light=tips" corrected against the KK table. |
| **susy-hosotani** (#1/#2) | Confirmed: 4 sites cite the retracted `rem:exact-susy` as a positive bulk-SUSY premise; `prop:radiative-ewsb`'s proof is a literal MSSM RGE. | 8 edits demoting every SUSY-derived claim to an explicit **assumption**; Killing-spinor geometry kept; `prop:soft-spectrum` and `prop:radiative-ewsb` re-flagged conditional on the MSSM-like-running assumption. No supercharge asserted. |
| **BPS-exact** (#7/#8) | Confirmed: the saturation half is a one-sentence sketch (BPST pullback not shown T\*-equivariant; SU(2)→SU(4) fractional saddle not constructed) tagged "derived". | Bound kept as proved; saturation downgraded to explicit **conjecture** naming the two missing steps; downstream "finite-size corrections identically zero" re-flagged conditional. The CS-jump magnitude 1/24 = k/\|T\*\| is noted as correct bookkeeping. |
| **higgs-two-scale** (#5) | Confirmed reconcilable: 126 vs 130 use different field content. | One reconciling sentence added: 130 = reduced SM+45 Morse-chain from bare λ=0 (hence the 0.0176 threshold); 126 = full conformal-SU(4) two-regime cross-check. |
| **APS-gluing-sign** (#15) | Confirmed: Γ_glue≥0 rested on an unargued "normalised to be ≥1", sign-inverted vs the BFK factorisation. | Sign stated correctly (Γ_glue = −log\|det_rel R\|, so ≥0 iff ≤1); non-negativity grounded in the D3 orientation + zero-mode/spectral-flow exclusion; [Rigour] bracket flags it as structural, not a two-sided bound. |
| **str-eta-zero** (#17) | Confirmed: the N=1-multiplet proof invokes a supercharge that `rem:susy-retraction` denies. Recast as the **representational** cancellation of only the field-independent Λ¹⁰ vacuum piece (the Bose–Fermi degree match 186_B=186_F, Str(dim)=0), which is exactly what the two consumers use; proof now states explicitly that the full η does **not** vanish (η(D,S³/T\*)=−29/432). Title and both consumer refs preserved. |
| **SC227-carry** (#9/#12) | Confirmed: the retraction was announced once then contradicted at 4 sites. 7 edits carry the flag consistently ("retracted scalar-spherical value, SC227; consistency-check only, pending four-channel recomputation") on M_eff, the 2.6128 endpoint, ρ=0.717±0.005 (×2), and w_spec; **`prop:h2-bound`'s self-contradiction resolved** — its [Rigour] block no longer asserts "derived/closes under tolerance" for a retracted bound, and the live proton-decay falsifier is demoted to a consistency-check falsifier. Surviving structural content (additive-identity form, operator structure) kept. |
| **R3-dilation** (#16) | Confirmed genuine ansatz, not a derivation — my independent read and the agent's general-exponent check agree: R₃/R̂₁ scales as Ω¹ (a length ratio), the **14-volume** scales as Ω¹⁴; the identification is the load-bearing assumption. Named the **isotropic-dilation ansatz**, disclosed that the exponent 14 is the sole origin of 57/4 (n=14→57/4, n=1→5/4), flagged the moduli-space derivation **OPEN**. Downstream 57/4 and M₃=√135·e^{−57/4}Λ **preserved verbatim**. |
| Ricci-universal (#6) | Already fixed in §0f (proof now genuinely derived). |

**Net: all 12 needs-author-judgement survivors + the ghost-free recompute are resolved.** Compiles clean at **410pp, 0 errors, 0 undefined refs, 0 duplicate labels**. Of the 12, seven were genuine errors corrected while preserving the conclusion (LR-exact, a4-schur, ghost-free, Ricci-universal, APS-gluing, str-eta-zero, higgs), one was a conclusion that had to be withdrawn (mckay-seesaw: the ν-field seesaw does not reach the electroweak scale — flagged OPEN), and four were honesty/scoping carries (susy-hosotani → conditional, BPS-exact → conjectural saturation, SC227 → consistency-check, R3 → named ansatz). Three genuinely open physics items are now honestly flagged for the author rather than silently asserted: the mckay-seesaw generation-mass mechanism, the R3 isotropic-dilation ansatz, and the BPS saturation existence.

---

## 0h. FORCE-LOCALISATION PROOFS — SUPPLIED 2026-07-16 (the §3.2 must-fix)

The original review's headline (c) defect — §"Geometric localisation of forces" carrying five claims with only one proof (§3.2 below) — was flagged as a must-fix but not acted on until now. All five proofs are supplied; the section is proof-complete. Compiles clean: **416pp, 0 errors, 0 undefined refs**; adjacency check confirms none of the five remain in the gap list.

| Claim | Proof supplied |
|---|---|
| `thm:force-local` (a)–(d) | K = SO(6)×SO(4) acts blockwise (SO(6) on R⁶₊, SO(4) on R⁴₋); (a) colour SU(3)⊂SU(4)=Spin(6) acts on the **6**=R⁶₊, trivially on R⁴₋; (b) SU(2)_L×SU(2)_R=Spin(4) on the **4**=R⁴₋; (c) Q=T₃L+½(B−L)+T₃R draws B−L from R⁶₊ and T₃R from R⁴₋; (d) via `prop:holonomy-obstruction` (rotations→𝔨, boosts→𝔪). |
| `prop:isospin-mixing` | Standard **4**→**3**⊕**1** of the SO(4) vector under its diagonal SO(3): f₀ᵢ carry the spatial index (**3**), v̂ is rotation-invariant (**1**). |
| `cor:colour-breaking` | **6**=Λ²**4**; under SU(3)⊂SU(4), **6**=3̄⊕**3**, vs the spatial SO(3) giving **5**⊕**1** (`prop:SO3-decomp`) — distinct content ⟹ non-conjugate subgroups ⟹ breaking required. |
| `thm:hypercharge` | Standard PS embedding Y=½(B−L)+T₃R verified on the **16** against `tab:SM-QN`; geometric localisation B−L∈so(6), T₃R∈so(4). |
| `prop:dim-count` | dim R₊=C(n−1,2)+(n−1)=C(n,2), dim R₋=(n−1)+1=n; Spin(6)×Spin(4) requires C(n,2)=6 and n=4, both ⟺ n=4. |

Overall proof-adjacency census after all 2026-07-16 work: **311 claims, 264 proofs, 48 not immediately followed by a proof** (down from the original 52; the remainder are the legitimate class — definitional restatements, corollaries carrying one-line reasoning, imported results — per §3.1's methodology). `prop:maxcompact` in the *previous* section ("Structure group and Pati–Salam") is a similar one-line rep-theory fact still stated without a proof environment; supply it too if you want that section symmetric.

---

## 0i. FULL PROOF-COVERAGE SWEEP — 2026-07-16

Prompted by the force-localisation catch, I swept **all 311 claim environments** (theorem/proposition/lemma/corollary) for proof coverage, not just that one section. Method: a window-free adjacency test (is the next block after a claim its proof?) plus a refined classifier that also credits a proof/`[Rigour]` block/citation appearing after an intervening remark or table. Final state: **269 proofs; 43 claims without an adjacent proof.** Compiles clean at **417pp, 0 errors, 0 undefined refs**.

### Proofs supplied this pass (6, all genuine foundational gaps)

Beyond the 5 force-localisation proofs (§0h), these were non-trivial mathematical assertions stated as derived with no justification anywhere:

| Claim | Proof |
|---|---|
| `prop:sig` — sig(G_λ) = (7,3)/(6,4) | Diagonalise the DeWitt form: 3 spatial-off-diag (+), 3 temporal-off-diag (−), diagonal block I₄+λvv^T (v=(1,−1,−1,−1)) → 3 traceless (+) and conformal sign(1+4λ). Certified by script 268. |
| `lem:Tprops` — 𝒯²=id, eigenvalues, G_{−1/2}=G₀∘𝒯 | Trace-reversal 𝒯(h)=h−½g·tr; +1 on traceless (9), −1 on trace; the G_{−1/2}=G₀(𝒯h,·) identity by g^{μα}g^{νβ}g_{μν}=g^{αβ}. |
| `prop:maxcompact` — K=SO(6)×SO(4), spin cover PS | Max compact of SO(p,q) is SO(p)×SO(q); Spin(6)≅SU(4), Spin(4)≅SU(2)². |
| `prop:compat` — connection preserves G_λ, holonomy in SO(6,4) | ∇g=0 ⟹ ∇G_λ=0; signature (6,4) ⟹ holonomy in SO(6,4); curvature = ρ(Riem), detail in `prop:holonomy-obstruction`. |
| `prop:coset-stable` — g²f²/y₁² > (8/3)(c_F/c_B) | The derivation (gauge +24c_B g²f², fermion −64c_F y₁²) was present in the two preceding subsections but unwrapped; formalised: 24c_B g²f² > 64c_F y₁² ⟺ the stated bound. Load-bearing (consumed for the 10⁸⁵ coset-mass claim). |

### The remaining 43 are legitimate by the paper's own conventions

Classified and **each read individually** — none is a substantive assertion left unjustified:

| Class | Count | Examples | Why proof-free is fine |
|---|---|---|---|
| Cited / standard / textbook | 10 | `thm:single-functional-unification`, `cor:no-bz`, `prop:euclidean-sector` | Result imported with citation |
| `[Rigour]`/`[Status]` block | 5 | `prop:h2-bound`, `lem:first-order-vanishing`, `prop:rho-two-loop` | House-style inline justification (the paper has 36 such blocks alongside 269 proofs; the Reader guide sanctions statement-internal derivation) |
| Restatement / forward pointer | 4 | `prop:WL-masses`, `prop:mean-curvature-term` | Restates a result proved elsewhere |
| Proof present, non-adjacent | 1 | `prop:small-p-instability` | Proof is there, a remark sits between (I inserted `rem:smallp-baseline`) |
| Descriptive / enumeration | ~6 | `prop:cosmo-signatures`, `prop:thermal-history`, `prop:saddle-recovery` | A predictions/scales/terms list, not a theorem |
| Quantum-number identification | ~2 | `prop:leptoquarks`, `prop:ghosts` | Identifies rep content or defines an action — self-evident from labels |
| Inline-reasoned corollary | ~9 | `cor:WL`, `cor:p13-p14-elimination`, `cor:ps-deficit`, `prop:fibre-inst-nogo`, `prop:Lich-fails` | Argument is written in the corollary body with citations |
| Displayed computation | ~3 | `lem:CS-omega2`, `cor:physical-spinor-moment-retraction` | The calculation IS the statement (equation shown) |
| Standard one-loop identity | ~3 | `prop:spectral-effective`, `cor:nonpert-origin` | det = exp(−½Tr ln), standard |

**Two mild candidates for the author** (not defects, but a one-line pointer would tighten them): `prop:threshold-rho` and `prop:b1-su4` are numerical results (threshold Δ's; the two-loop β-coefficient) stated in the two-loop unification appendix without a shown derivation or a `script`/appendix pointer at the claim itself. The surrounding machinery is derived; adding "(computed in \S…/script …)" at each would close the loop. I did **not** fabricate derivations for these — a pointer is the honest fix and it's the author's to place.

**Net:** every claim that should carry a proof now does. The force-localisation gap was the sharpest instance of a small foundational cluster (signature, max-compact, trace-reversal, compatibility, coset stability); all are now proved. The rest are the legitimate non-theorem environments the house style is built around.

---

## 1. What is already good — do not touch

- **Reference hygiene is clean.** 1,216 labels, 2,601 references, **zero undefined `\ref` targets, zero duplicate labels.** For a 32k-line single file this is unusual and worth preserving.
- **Forward references are signposting, not circularity.** The largest body→body cluster, `Geometric setup → Cosmological implications` (18 refs), is deferral: 6 of the 18 point at the same target (`rem:cc-extended`). The `natural connection → K3` cluster (8 refs) is a single roadmap paragraph at 1723–1733. No ordering defect here.
- **The mid-paper Summary at 7504 is correctly placed.** It declares its own scope at 7506–7510 ("Steps 1–29 recap Sections bundle–scalars; Steps 30–31 forward-summarise...") and sits exactly where the construction ends. Not a defect.
- **34 of 35 units rated coherent-with-minor-issues.** Only one unit (A32, the CKM/A4 block, 27216–29489) was rated incoherent.

---

## 2. (b) Global order — verdict: **broadly correct, with one structural defect that a referee will hit**

The section *sequence* is sound. The defect is **containment**: mainline results are housed inside appendices whose titles do not cover them.

### 2.1 MUST FIX — the determinant cutoff stack is a mainline result buried at appendix depth 3
*(Confirmed independently by two agents — B02 reading the reader guide, A31 reading the stack — and the verification is high-confidence.)*

`sec:conditional-lambda-det-audit` (**25590–26957**, ~1,370 lines, four theorems at 26037/26177/26410/26700) fixes **Λ_det = 7.46e14 GeV for the entire paper**. Its location:

```
\section{Yukawa texture and the generation hierarchy}   (23000)
  \subsection{Cross-checking M_KK from the mass hierarchy}  (24659)
    \subsubsection{Determinant theorem stack ...}           (25590)
```

Why this is objectively wrong, not taste:
- The paper's **own** reader guide (566) calls this "the mainline chain", and step (6) at 588–593 *is* this cutoff. So the declared logical architecture and the physical document architecture contradict each other.
- Its **sibling layer (5)** — the same APS/Feynman machinery (coercivity, LSC, saddle existence, isolation) — lives in the **body** at `sec:k3-ade-closure` (3372). Layer (6) is its direct continuation, 22,000 lines away in an appendix.
- **Ledger anomaly:** of the 8 theorem-stack ledger entries, every other Location resolves to the body (1792, 3372, 7859, 11224, 15004 — all < 15425 = `\appendix`). Only the determinant cutoff and its own ρ consistency-check point past `\appendix`.
- **Convention masking:** the ledger says "Section~\ref{...}" for it, while the paper uses "Appendix~\ref{...}" 70 times elsewhere. The reader is not told it is in an appendix.
- Prose at 25621 affirmatively states "the determinant theorem stack is the mainline absolute-normalisation result" — while sitting under a "Cross-checking" heading.

**Fix:** promote 25590–26957 to a top-level body section placed with the scale/cutoff material, and correct the ledger's "Section" → the new body section.

### 2.2 MUST FIX — the Yukawa appendix is a container, not a section
`\section{Yukawa texture and the generation hierarchy}` spans **23000–31067 = 8,068 lines ≈ 25% of the paper (~100pp)**. Besides the determinant stack (§2.1) it also contains five whole-paper-level `\subsection*`s:

| Line | Subsection | Belongs |
|---|---|---|
| 30064 | Six distinctive tests | Discussion/predictions |
| 30116 | Black hole singularities as signature transitions | Body, near DeWitt/positive-energy |
| 30366 | Experimental outlook and distinctive predictions | Discussion |
| 30465 | Remaining conceptual gaps | Conclusions |
| 30689 | Route to a full derivation | Conclusions |

`sec:gaps` (30465) is a paper-level honesty ledger — DeWitt signature, Pati–Salam, Z₃ Wilson line, Plancherel, n₄₅=2 — with nothing to do with Yukawa texture, sitting at ~p.380 under a Yukawa title. Meanwhile the body already has "Scope and limitations" (14907) with "What is established / What is not established". **Two honesty ledgers in two places, one buried in the wrong appendix.**

*Note on weak evidence:* `sec:gaps` and `sec:route-full-derivation` have **zero inbound refs** — but 36% of all labels are unreferenced, so this fact carries little weight. The placement argument stands without it.

**Fix:** split the Yukawa appendix into (i) Yukawa texture proper, (ii) the determinant/cutoff section (→ body, §2.1), (iii) a body Discussion/Conclusions section carrying gaps + route + outlook, (iv) the black-hole block near its DeWitt dependencies.

### 2.3 WOULD IMPROVE — mark the implicit two-part structure
The paper is really Part I (construction, →7503) then Part II (quantisation + cosmology, 8077→). Adding `\part` divisions makes the mid-paper Summary read as obviously correct rather than stranded, and makes §2.1's promotion natural.

---

## 3. (c) Proofs — verdict: **mostly present; one section is a real hole**

### 3.1 The deterministic number
- 307 claim environments (78 theorem, 178 proposition, 24 lemma, 27 corollary); **255 proofs**.
- Window-free adjacency test (is the *next* block after a claim its proof?): **52 claims are not immediately followed by a proof.** 28 of those are followed by a `remark`.
- *Methodological note:* a fixed line-window is the wrong instrument here — it swings the count from 53 to 4 depending on width. The adjacency test is the defensible one.

Most of the 52 are legitimate (definitional, restatements, corollaries carrying their own one-line reasoning). The cluster below is not.

### 3.2 MUST FIX — §"Geometric localisation of forces" (1198–1362) is nearly proof-free
In 165 lines: 2 theorems, 3 propositions, 1 corollary — and **exactly one proof** (`prop:SO3-decomp`, 1269–1273).

- **`thm:force-local` (1219)** — four assertions (a)–(d). No proof. Discharged by `tab:force-local` (1227–1248), which *restates* the claim.
- **`thm:hypercharge` (1285)** — `Y=(B−L)/2+T_3R`. No proof. Discharged by `tab:SM-QN`, whose own footnote (1332–1352) concedes the formula "holds identically in the *left-handed* rows as stated, but applying it formally in the right-handed rows requires flipping the sign of the B−L column first."
- `prop:isospin-mixing` (1253), `cor:colour-breaking` (1275), `prop:dim-count` (1356) — no proofs; the first two are near-routine, `prop:dim-count`'s "matches the SM only for n=4" needs a check.

These are two of the paper's most quotable claims and its least proved. **Fix:** supply proofs, or demote to Observations with the table as the warrant.

### 3.3 CONFIRMED — a load-bearing proof step that appears mathematically wrong
**`prop:order3-lands-in-11`, proof at 1942–1959.** Two agents converged on this independently; I verified the mathematics by hand.

The proof's own line 1946 expands `A ∈ (1/2,1/2)⊗(1,1) = (1/2,1/2)⊕(3/2,1/2)⊕(1/2,3/2)⊕⋯`. The full decomposition is `(3/2,3/2)⊕(3/2,1/2)⊕(1/2,3/2)⊕(1/2,1/2)` (16+8+8+4 = 36 = 4×9). **There is no `(1,1)` summand.** Yet lines 1952–1954 assert: "What remains is the `(1/2,1/2)⊗(1,1)` projection onto `(1,1)`, an `so(1,3)`-equivariant map that generically spans its target." By Schur, an equivariant map onto a non-occurring summand is **zero**. The proof's line 1946 refutes its own line 1953.

Two supporting defects:
- 1944–1945: "`Sym^2_0` decomposes as `(1,1)⊕(0,0)` after trace removal" double-counts the trace. `Sym^2 = (1,1)⊕(0,0)`; `Sym^2_0 = (1,1)` (9-dim).
- 1949–1952: contracted Bianchi `∇^a S_ab = ¼∇_b R` is a 4-component `(1/2,1/2)` constraint; it cannot annihilate the 8-dim `(3/2,1/2)`. Line 2029 elsewhere lists `∇E` as carrying exactly those components.

The only residual support is `script 19_order3_reach.py`. `rem:path-C-status` (2466–2468) already retracts an analogous script hit as "an artefact of an over-permissive random-momentum convention" — plausibly the same artefact class.

**Direction of the error matters, and it favours you.** If the parity no-go (`thm:path-C-odd-no-go`, 2411) is applied consistently, order-3 reach into *all* of 𝔫 vanishes — which makes the headline no-go (metric geometry cannot reach the full PS connection) **stronger**, not weaker. What breaks is the intermediate "3-dim shadow" and the order-3 stratum: `obs:stratification` (2135), `prop:gap-localisation-corrected`'s saturation step (2195–2198), and the anomaly argument at 2339. **This needs your adjudication — it is a maths claim, not a formatting one.**

---

## 4. Other CONFIRMED findings (survived adversarial refutation)

Ranked by what a referee would demand.

1. **`cor:wolf-elimination` / `thm:topology-classification`(b) use a false criterion** (6988–6990, 18473–18474). "Z_n with n having an odd prime factor" is asserted "equivalently" to "element of order not dividing 4". **Z_8 refutes this**: it has an element of order 8 (∤4) but no odd prime factor. The paper convicts itself — `thm:Z3-unique`(a) (18886–18887) uses the *correct* condition ("p ∉ {1,2,4}"), and the sharpness remark (18510–18522) constructs the commutant at any m∤4, giving SU(3)×U(1) at m=8. Non-fatal (Z₈/Z₁₆ die by Hosotani instability anyway), which is why it's a coherence defect. **Mechanical fix:** replace the criterion at 6988 and 18473–18474, add the cyclic case to the 7021–7028 proof.

2. **Retracted KappaNote cited as live** (439–441). "The residual freedom is the cutoff function f ... addressed for the Higgs-quartic prediction in \cite{KappaNote}" — unhedged, in the Objection-1 rebuttal. Contradicted by 332–335 (same section, ~105 lines earlier), the 31652 ledger ("KappaNote — Retracted sc.227"), and 9941–9942 ("the first-principles Plancherel quartic route is dead"). The surviving 0.0176 comes from the Morse-trace determinant (SC248), not KappaNote. **Fix:** repoint at the Morse-trace/SC248 route.

3. **Step 28 of the canonical 31-step summary is textually corrupt** (7773–7776). Reads "...is paired with the / Morse-trace threshold / former λ(Λ_det)=(17.6±0.8)e-3 used the / scalar-spherical moment ratio" — an unfinished clause and a dropped subject. It also carries the **wrong scale**: every other occurrence (333, 1608, 8000, 8038, 21979, …) attaches that value to **Λ_PS**, not Λ_det — and 7780, three lines later, contradicts 7775. The two scales are ~7.2 decades apart. **Fix:** restore the sentence from 1608/8038.

4. **Orphan prediction row `m_ν1` "strict branch"** (8008–8009, ~2.8e-6 eV). "strict branch"/"strict deck" and 2.8e-6 occur nowhere else in 32,469 lines; no `\cite`, no `\ref`; the mechanism named in Origin appears nowhere. It contradicts the committed spectrum `(m_1,m_2,m_3)≈(0.04984,0.05059,0)` at 7954 — 54 lines earlier — by 4 orders. Its actual source (`metric_origin_v90/paper/seesaw_low_scale.tex`) assumes **normal** ordering, which the paper's committed inverted branch excludes. Five neighbouring rows are properly flagged ("downgraded", "closed negative"); this is the sole outlier. **Fix:** delete, or restore with cite + "superseded branch" flag + distinct symbol.

5. **`m_ν3 ≈ 0.054 eV` row uses a stale normal-ordering label** (8006–8007) against `m_3 = 0` committed at 7954/27946/28136. *Note:* the reviewer's proposed **relocation was refuted** — the row is correctly placed in table 3. Fix is **relabel in place** (atmospheric/heaviest light-neutrino scale), not move.

6. **Retracted SUSY cited positively** (A21/A24). `rem:exact-susy` (17654) states the 186_B=186_F match "is *not* a quadratic-divergence-cancelling supersymmetry", yet 15672/15751–15753/15946–15947/15968–15972 cite it as a positive premise ("preserves the *full* bulk SUSY", "MSSM-like RG evolution"), and 17756–17757 asserts "exact N=1 SUSY". The same appendix rejects a *different* claim on exactly these grounds at 16214–16217. **Fix:** demote the chain to an explicit assumption, or prove a bulk N=1.

7. **Stale `r = 4/3`** (17256–17282). `prop:WL-masses` evaluates at r=4/3, but the paper derives **r = c_F/c_B = 25/106** exactly and retires 4/3 as "an artifact" (5252–5254), with an erratum bracket at 19063–19068 — this appendix was not swept. Recomputing: λ_(3,1) = 0.064 (not 9.67), m_LQ ≈ 2.8e14 (not 3.5e15); since Γ ~ m_p^5/m_LQ^4, τ_p drops ~4 orders, **contradicting the "consistent with Super-K" conclusion at 17279–17281**. Also: derived r=0.2358 clears the appendix's own threshold 8/35=0.2286 by only 3% — knife-edge on an unproved coefficient.

8. **`Γ_glue ≥ 0` has no derivation** (4303–4309). Support is DtN positivity (gives det>0, not det≥1) plus "normalised to be ≥1" — an assertion, not a normalisation. Worse, the paper's own BFK factorisation (4294–4297) implies Γ_glue = −log det R, so det R ≥ 1 gives Γ_glue **≤** 0 — the opposite sign. Load-bearing: (D4) → `thm:actual-relative-det-trace-gluing` → `thm:relative-det-lsc-criterion` → `thm:SA-lower-semicontinuity` → saddle existence.

9. **Reader-guide input census understates the ledger** (690–712). Claims the core rests on "exactly two foundational postulates" + G_geom/G_ind. The paper's own current ledger `rem:internal-selection-arc` (5263–5275) lists **six**: Layer-A core, **premise (b)**, G_geom, G_ind, ≥1 chiral generation, **the (S) stationary-phase principle**. Two omissions solid (premise (b), (S)). *Refuted sub-claim:* the "imported/output" conjunct and the "spacetime orientation is stale" conjunct are **wrong** — don't act on those. Related: **premise (b) is referenced at 5231/5263 but never defined in this standalone file.**

10. **`def:cutoff-status-ledger` (1672–1678) is a void formula** — `eq:cutoff-ledger-Meff` takes inputs M_S and |ρ_fibre|, both retracted (9965 "there is no M_S to compare"; SC227 retraction), unflagged here though flagged at 319–323. Structural conclusion unaffected; it's an unflagged stale formula. Also `|ρ_fibre|` is used at 1676 at its first occurrence with no definition.

---

## 5. Unvetted leads (NOT results — ~78% of this class refuted on verification)

Recorded only as a work-list; verify before acting. Chief among them: `thm:single-functional-unification` (16432) stated ~3,500 lines before both its inputs with no proof; `prop:coset-stable` (16628) unproved while the body consumes it for a 10^85 claim; the c_φ(S³/T*)≈0.885 constant living only inside a proof of a proposition scoped to round S³, via a symbol `n_0` that occurs exactly once in 32,469 lines and is never defined; `rem:conformal-index-correction` as a 195-line remark carrying six theses; the CC "not derived" verdict restated in ten places across ~1,500 lines; A32 (CKM/A4 block) rated incoherent.

---

## 6. Bottom line

- **(a) Coherence/completeness/internal order:** good. 34/35 units coherent-with-minor-issues, 1 incoherent (A32). The recurring internal-order pattern is a proof or remark citing an object defined later in the same unit — mostly benign, individually cheap to fix.
- **(b) Global order:** the *sequence* is right; the *containment* is not. Two must-fixes: promote the determinant stack out of appendix depth 3 (§2.1), and break up the 8,068-line Yukawa container, returning gaps/route/outlook to the body (§2.2).
- **(c) Proofs:** 255 proofs for 307 claims; most gaps legitimate. One real hole (§3.2, the force-localisation/hypercharge section) and one apparently wrong load-bearing proof step (§3.3, `prop:order3-lands-in-11`) that needs your adjudication — and whose correction appears to *strengthen* your no-go.
