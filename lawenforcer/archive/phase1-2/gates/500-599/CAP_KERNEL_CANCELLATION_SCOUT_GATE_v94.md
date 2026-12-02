# The cap-kernel cancellation scout (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 581 — 2026-08-12 (cap-kernel construction commission, stage 1 of 3)**
**Certificate:** `scripts/581_kernel_cancellation_scout.py`
**Commission:** user-directed: attempt the normalized cap-kernel construction
(the 458-named missing objects) and run the g.580 island test. Stage 1 =
the scout: extract the C2 spec, and prove the RATIO-CANCELLATION CENSUS —
which factors of the true-operator arm-pair magnitudes cancel in the
incidence coordinates `(r₁, r₂)`, and what minimal set must actually be
computed. **No postulate is made at any stage.**
**Consumes (read before registration, the sc.513 discipline):**
`BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md` (Gate C2 spec ~line 881; the
overlap formula ~line 491; the McKay triple ~line 801; the gate-438
postscript), `COMPLETED_WALL_KERNEL_VERTEX_CONSTRUCTION_GATE_v94.md`
(script 460: K/V/P closed algebraically, S-audit 0/5 — "the spatial
eigenproblem is now the only honest positive route"; the factorization
"physical five-slot vertex = internal Clebsch tensor × spatial wall/cap
overlap"; the phase quotient Φ_inv), gates 447–453 (the source theorem,
the proxies, the flux weight, the torsion triple, the census),
`CAP_FIVE_SLOT_MATCHING_IDENTIFIABILITY_GATE_v94.md` (g.458: the missing
objects, verbatim), g.579/580 (the island; the required shape),
`LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md` (K_a = ker A_a =
Ran P_{0,a}; the boundary conditional expectation and EQUAL NORMS on
K₀,K₁,K₂ with the ONE ratio g₀/g₁ residual),
`BOUNDARY_MATTER_RESIDUE_GATE_v94.md` (g.441: covariance-diagonality
G = g₀P₀ + g₁(P₁+P₂); the fork g₀/g₁ ∈ {1, 167/25}),
`BOUNDARY_TORSION_GATE_v94.md` (g.452: the third candidate T₁/T₀ = 5.4713;
conjugate equality), the monolith's `thm:no-interior-cover` and
`prop:character-confinement` (the deck is a boundary label on W, NOT a bulk
action; the kernels' Cauchy data live in single χ_a-isotypic subspaces),
`thm:k3-index-localization` (cap kernels vanish; index localizes on W),
the exact S³/T* twisted Dirac tower (sc.210/221/330/383/567 machinery:
λ = ±(k+3/2), m₊/m₋ from character sums; per-irrep first occupied levels
(0,3,3,0,2,2,1); η ledger 167/144, −25/144, −25/144; class-sum formula),
g.549–552 (the KN venue verbatim; ε a pure scale; η the genuine modulus),
g.573 (E₆(−1) definiteness: flux classes automatically ASD — topological
data η-blind, so η-dependence enters only through PROFILES).

## 1. The extracted target (the spec, fixed before the census)

The five cap-flux-sourced slots are `c_cap = (m₁₂², d₁, d₂, b₁, b₂)` with
the committed deck-charge table `{(00):0, (12):0; (01):1, (02):2, (11):2,
(22):1}` — `d₁ = M₁₁`, `d₂ = M₂₂`, `b₁ = M₀₁`, `b₂ = M₀₂`.  The committed
overlap formula (compression §5) is

    (D_F)_{aα,bβ} = ∫_W ⟨ψ_a(w) ⊗ e_α, Φ(w)(ψ_b(w) ⊗ e_β)⟩ dvol_W(w),

with ψ_a ∈ ker A_a normalized on the completed wall.  Script 460 proved
the internal 10·16·16 tensor is family-blind (one common witness factor;
family dependence enters only through the spatial overlaps and the family
rephasing law Y_ab ↦ e^{i(θ_a+θ_b)}Y_ab).  Gate 447 (S3) proved the
charged entries are sourced ONLY on the cap (bulk/boundary constraint rank
kills them; cap constraint rank zero); gate 451 proved the source profile
is the flux density, core-concentrated at 95.8%.  The island coordinates
are `r₁ = BC/((AB+CA)/2)`, `r₂ = min(AB,CA)/max(AB,CA)` with the g.458
registered lift `(d₁, d₂, b₁, b₂) = (BC, BC, AB, CA)`; the g.580 island is
`r₁ ∈ [1.60, 1.72] × r₂ ∈ [0.69, 0.80]`, NO-like only.

**The factorization to be audited (declared):** for the four charged
entries, with unit-boundary-data cap extensions ĥ_a and the committed
carrier weights (w₀, w₁, w₂) = (g₀, g₁, g₁) (g.441's exact two-parameter
covariance-diagonality family — conjugation forces w₁ = w₂),

    |M_ab| = C_vertex · S_Φ · (w_a w_b)^{−1/2} · Î_ab ,
    Î_ab = ∫_cap ĥ_a ĥ_b φ dμ  (the cap profile overlap),

where C_vertex is the family-blind internal factor, S_Φ the overall scalar
normalization (the 0.51 ± 0.03 amplitude class), and φ the unit-normalized
charged scalar profile.

## 2. Frozen computations

- **T1 — the boundary tower, exact.**  Recompute the S³/T* twisted Dirac
  tower per Z₃ character from the committed character machinery (T* as 24
  unit quaternions; Chebyshev χ_j; m_s(j) = (1/24)Σ_g ω^{−s·c(g)}χ_j(g);
  d_k^{(s)} = (k+2)m_s(k/2) + (k+1)m_s((k+1)/2)).  Exhibits required:
  (i) trivial-sector degeneracies (2,0,0,0,0,6,8) — the committed 210
  anchor; (ii) first occupied levels per character (0, 3, 3) — the
  committed 567 gap table restricted to the three 1-dims; (iii) conjugate
  tower equality m₁(j) = m₂(j) for all 2j ≤ 40 — the committed 221 T13/T18;
  (iv) the function-side (Molien) minimal equivariant degrees (0, 4, 4)
  with NO T*-invariant below degree 6 (E₆ invariant degrees 6, 8, 12) and
  the degree-4 space = exactly χ¹ ⊕ χ² — the collar-exponent pairing
  d₁ = d₂ is an EXACT tower fact, not a modelling choice; (v) the η
  ledger by the committed class-sum formula: 167/144, −25/144, −25/144.
- **T2 — the cancellation census, exact linear algebra.**  Build the
  log-magnitude incidence matrix of the four charged entries over the
  declared factor basis [log C_vertex, log S_Φ, log g₀, log g₁, log Î₀₁,
  log Î₀₂, log Î₁₁, log Î₂₂] per §1; push forward to (log r₁, log r₂)
  with BC = (|d₁|+|d₂|)/2, AB = |b₁|, CA = |b₂|; compute EXACT null
  directions.  Required verdicts (else the STOP-rule fires): C_vertex and
  S_Φ null in BOTH coordinates (the 542 wall is evaded — no absolute
  normalization enters); r₂ carries ZERO g-dependence; r₁ carries exactly
  (g₀/g₁)^{+1/2}; the cap data enter (r₁, r₂) only through the two ratios
  (Î₁₁Î₂₂-mean)/(Î₀₁Î₀₂-mean) and Î₀₁/Î₀₂.
- **T3 — the committed-fork regression.**  The residual r₁ factor is the
  committed S-VII carrier-metric ratio with the committed three-way
  candidate set {Haar 1, η-weighted 167/25, torsion T₁/T₀}: regress
  167/25 = |η(χ₀)|/|η(χ₁)| from the exact class-sum η ledger, and
  T₁/T₀ = 5.4713 (√ = 2.3391) against g.452's committed values; the r₁
  multipliers √(g₀/g₁) ∈ {1, 2.5846, 2.3391} (and inverses, since the
  orientation convention is not committed — both directions carried).
- **T4 — the STOP-rule and the minimal compute set.**  Adjudicate the
  commission's stop condition: does any factor of (r₁, r₂) require an
  ABSOLUTE normalization (the g.542 wall)?  If yes: STOP, report, do not
  rebuild the spatial package.  If no: print the frozen minimal compute
  set for stage 2 (gate 582) and the adjudication plan for stage 3 (583).

## 3. Pre-registered exits

- **Exit 1 — CENSUS CLOSES:** T1 anchors pass; T2 proves the
  cancellations; the minimal compute set is exactly {the four cap profile
  overlaps Î_ab at the committed KN venue} + {the committed discrete fork
  for r₁ only}.  Stage 2 proceeds.
- **Exit 2 — STOP-RULE:** some factor of (r₁, r₂) fails to cancel and is
  not a committed discrete datum (an absolute normalization survives).
  Deliverable: the named factor and the statement that the 542 wall
  stands; stages 2–3 do not run.
- **Exit 3 — MACHINERY:** a committed anchor (T1) fails to regress; fix
  implementation only, or report the discrepancy verbatim.

**Rails (verbatim, all stages):** no postulate made; 458/459/579/580
extended, never overwritten; registration frozen before each stage's
evaluation; [PASS] computed vs [ASSERT] named-import tallied separately;
the g.572 locus rule (committed formulas used only on their loci; the 459
bands/envelope verbatim); route (iv) (numerical PDE / spatial package)
FORBIDDEN; rows 2/10 untouched; monolith untouched; the D-block stays
open; matched effort on whichever island outcome.

**Hand scout, disclosed (the 570/573 idiom):** my registration-time
expectation is ~85% Exit 1 — the census structure was visible by hand
before this document was written (the ratios are same-type quadrature
ratios; the committed equal-norms + two-parameter carrier metric statement
was located at LOCAL_ADE :272-290 and g.441; the conjugate tower equality
is committed).  The genuine uncertainties deferred to stage 2: whether the
KN kernel-vector tip profiles reproduce the exact tower exponent
DIFFERENCES (the certification anchor that route (i)/(ii) rests on), and
what the true Î ratios come out to be.  Nothing in this scout's own
computations is contingent — it is exact arithmetic + exact linear
algebra; the risk is concentrated downstream, as it should be.

*(Everything above this line was written before the script was run.)*

---

## 4. Results (2026-08-12; script 581, **17/17 computed + 1 asserted, first run**)

**VERDICT: EXIT 1 — THE CENSUS CLOSES.  `(r₁, r₂)` need NO absolute
normalization; the minimal compute set is four cap overlaps plus the
committed discrete fork (r₁ only).**

- **T1 (the boundary tower, exact):** group census (24; traces ±2, ±1, 0;
  cosets 8/8/8); conjugate coset sums equal for all 2j ≤ 40 ⟹ m₁ = m₂
  EXACTLY; trivial-sector Dirac degeneracies (2,0,0,0,0,6,8) — the sc.210
  anchor; **first occupied levels (0, 3, 3)** — lowest |λ| = 3/2 (χ⁰) vs
  9/2 (χ¹ = χ², exactly degenerate); Molien: no T*-invariant in degrees
  1–5, invariants regressed at 6 and 8, **the degree-4 space is exactly
  χ¹ ⊕ χ²** (N₄ = (0,1,1)) — the charged collar exponents are
  pair-degenerate at tower level; the class-sum η ledger regresses exactly
  (167/144, −25/144, −25/144).
- **T2 (the cancellation census):** C_vertex and S_Φ cancel EXACTLY in
  both coordinates (machine precision; common-factor theorem, not a
  linearization) — **the internal Clebsch and the overall amplitude (the
  g.542-wall object) never enter (r₁, r₂)**; r₂ is carrier-fork-FREE
  exactly; r₁ carries exactly √(g₀/g₁); the cap data enter only through
  mean(Î₁₁, Î₂₂)/mean(Î₀₁, Î₀₂) and Î₀₁/Î₀₂.
- **T3 (the fork):** 167/25 regressed from the exact η ledger; g.452's
  5.4713/0.4275 and g.453's three-way slot regressed; the r₁ multiplier
  table √(g₀/g₁) ∈ {1, 2.5846, 2.3391} (and inverses; orientation carried
  both ways downstream).
- **T4 (STOP-rule):** DOES NOT FIRE.  The commission's stage-1 stop
  condition (an absolute normalization survives in the ratios) is
  negative: every non-cancelling factor is either cap-computable or the
  committed discrete S-VII fork.  The frozen minimal compute set for
  stage 2 is printed in the certificate (base-ALE Kronheimer point at the
  committed moduli; three tip profiles with tower-certified exponent
  differences; the g.451 flux density as the primary scalar profile;
  four overlaps).

Stage 2 (gate 582) proceeds.  Next free script after this commission's
claims: 584.
