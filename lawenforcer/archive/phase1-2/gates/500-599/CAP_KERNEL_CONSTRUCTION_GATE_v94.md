# The cap-kernel construction gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 582 — 2026-08-12 (cap-kernel construction commission, stage 2 of 3)**
**Certificate:** `scripts/582_cap_kernel_construction.py`
**Consumes:** gate 581 (the census: minimal set = four cap overlaps + the
committed fork; STOP-rule negative), the cached committed venue
(`scripts/_448_stable_point.npz`, KN residual 7.44e-18;
`scripts/_451_shells.npz` = the committed per-shell Gram/flux/curvature
data, from which the committed fingerprints regress exactly:
core449 (0.3361, 0.7964, 0.4892), flux451 (0.2620, 0.8023, 0.3925),
curvature451 (0.5017, 0.5867, 0.7004) — verified before this
registration was frozen), gates 447–453, script 460 (the algebraic tiers
+ the phase quotient), the exact tower (g.581 T1), the g.572 locus rule.

## 0. What this gate constructs (the 458-named objects, at the declared grade)

Per gate 460's factorization the five-slot vertex = (internal Clebsch
tensor — explicit, family-blind) × (spatial cap overlap — absent).  This
gate constructs the spatial factor for the four charged slots at
MAGNITUDE grade in the committed chart, from committed machinery only:

1. **The family-kernel cap profiles ĥ_a(r)** (the "normalized ψ_a with
   controlled cap traces", collar tier): the exact leading boundary-tower
   modes per character.  Model A (primary): ĥ₀ = (r/R)⁰, ĥ₁ = |Φ₊|-shell
   profile ∝ (r/R)⁴, ĥ₂ = |Φ₋| ∝ (r/R)⁴, where Φ± are the degree-4
   χ¹/χ²-semi-invariants CONSTRUCTED by exact isotypic projection of the
   quartic space (ranks must regress N₄ = (0,1,1), g.581 T1e), with the
   angular moments taken on the conjugation-symmetrized committed angular
   set.  Model B′ (variant, labelled): ĥ_a multiplied by the
   sector-independent resolved-core envelope E(r) = ⟨tr Π_V P⟩_ang(r)
   normalized at R_int — the committed instanton kernel's V-density,
   which carries the ζ-resolution of the core that the pure tower model
   lacks.  Model spread = the declared core-model band.
2. **The scalar/Δ profile per entry** (the charged scalar leg): the
   committed per-pair channel densities.  PRIMARY (the committed
   torsion-favoured GRAM class, g.452 C-iv): D_ab(r) = the cached
   per-shell pair Grams Qsh.  VARIANT (labelled): the curvature class
   X_ab(r) (cached Xsh).  The 458-registered lift fixes the entry ↔
   pair assignment: (d₁, d₂, b₁, b₂) ← channels (BC, BC, AB, CA).
3. **The four overlaps:**
   Î_ab = Σ_{r ≤ R_int} wgt(r) · D_channel(ab)(r) · ĥ_a(r) ĥ_b(r),
   with wgt the committed shell measure 2π²r³dr/24.
   **PRE-RUN AMENDMENT (2026-08-12, before the certificate was first
   executed):** the original draft of this item said "the sum over the
   full committed grid (the channel densities are core-localized; no
   cutoff choice)".  That inherits the PROXY habit, and it is WRONG for
   the true-operator object: the charged-entry integrand exists ONLY on
   the cap — the wall side cannot source deck-charged entries at all
   (the committed covariance-diagonality theorem, g.441/447: character
   orthogonality forces charge-diagonal pairings wherever the deck
   structure lives).  The collar-tower kernels also grow outward
   (r⁴/r⁸), so an unbounded-domain integral is neither physical nor
   convergent against the Gram-density tails.  The integration domain is
   therefore r ≤ R_int — THE SAME committed cap edge as the
   normalization surface (one convention, one scan).  The R_int scan
   {1.5, 2.0, 3.0} now moves domain and normalization coherently.
4. **Normalization convention (declared):** unit kernel amplitude at the
   committed cap edge R_int = 2.0 — the committed 449 core-window edge,
   itself declared in the committed record from ε = 0.8.  r₂ is exactly
   R_int-free; r₁ scales exactly as R_int^{−4} (the collar-growth
   mismatch); the scan R_int ∈ {1.5, 2.0, 3.0} is reported as r₁'s
   declared convention systematic.  This is the honest residue of the
   "controlled cap traces" item: the trace surface is committed (the
   core-window edge), but r₁'s adjudication inherits its convention.
5. **Phases:** NOT constructed at this grade (magnitude-grade overlaps);
   the rephasing-invariant machinery (Φ_inv) is 460's and stays the
   named residual item together with m₁₂² (the census null direction).

## 1. Pre-registered anchors (K5: exhibit, don't import)

- **A1 (venue):** the cached stable point regresses (residual < 1e-8,
  kernel rank 4, lepton flatness 1.0); the three committed fingerprints
  regress from the cached shells to 4 decimal places (already verified
  pre-registration; the certificate re-runs them).
- **A2 (tower):** the isotypic projector ranks on the quartic space are
  (0, 1, 1) for (χ⁰, χ¹, χ²); Φ± reproduce the semi-invariance
  Φ(g₃·z) = ω^{±1}Φ(z) on the group elements to machine precision.
- **A3 (conjugation):** on the conjugation-symmetrized angular set the
  moments obey ⟨|Φ₊|^p⟩ = ⟨|Φ₋|^p⟩ (p = 1, 2) to grid precision — the
  pair-degeneracy of the charged collar sectors realized numerically.
- **A4 (envelope):** E(r) → const in the tail (flat asymptotics) and
  E is core-enhanced or core-suppressed as measured — reported either
  way; B′ anchors: E sector-independence is BY CONSTRUCTION (declared,
  not assumed equal to truth — the honest limitation of the core model).

## 2. Pre-registered outputs and kills

Outputs: the table Î_ab (2 kernel models × 2 scalar classes × 3 R_int),
the cap ratios R1_cap = mean(Î₁₁, Î₂₂)/mean(Î₀₁, Î₀₂) and
R2_cap = min/max(Î₀₁, Î₀₂), and the per-entry integrand localization
census (core fraction per entry).  NO island adjudication here (stage 3).

- **K1 (machinery):** A1 fails → fix implementation only.
- **K2 (named wall):** A2/A3 fail → the tower construction itself is
  wrong; report the failing object (the sharpest-exit deliverable).
- **K3 (validity):** if > 50% of any Î_ab integrand weight sits below
  r = 0.5 (the deep core, where the unresolved tower model is least
  valid), that entry's model-A value is labelled CORE-DOMINATED and the
  B′ spread becomes the operative uncertainty.

## 3. Hand scout (disclosed before evaluation)

From the committed shells I expect: the r⁴/r⁸ collar reweighting pushes
every entry's weight OUTWARD relative to the proxies; the bridge ratio
R2_cap should move from the proxy 0.687-class TOWARD 1 (the tail ratios
approach 0.94), i.e. INTO or THROUGH the island band [0.69, 0.80] from
below; R1_cap raw is suppressed by the extra (r/R)⁴ on the diagonals
against the core-localized channel densities — I expect R1_cap < 1, so
the island's r₁ ∈ [1.60, 1.72] will need the fork multiplier (2.34–2.58)
and/or sit convention-limited.  Genuinely uncertain: where exactly R2
lands, and whether the outward shift overshoots (r₂ → 1 would MISS the
island from above — the pairing-exact reading g.579 already excluded).
I can NOT call the joint outcome; that is stage 3's point.

*(Everything above this line was written before the script was run.)*

---

## 4. Results (2026-08-12; script 582, **14/14 on the corrected run; three disclosed defects/corrections**)

**VERDICT: EXIT 1 — CONSTRUCTED.**  Four overlaps per branch; the
diagonal pairing EXACT at this grade (derived, not imposed); the bridges
split; the table saved (`scripts/_582_overlaps.npz`).

**Disclosed defects and corrections (the 448→449 idiom — flagged and
repaired in the open, never silently):**
1. **Φ-extraction defect (first run):** the semi-invariants were first
   extracted as Hermitian eigenvectors of the isotypic averager — but the
   averager is an OBLIQUE idempotent in the monomial basis (the SU(2)
   action is not unitary there), so the eigenvector need not lie in the
   image.  Corrected to Φ_s = P_s·(generic vector), which lands in the
   image exactly; the phase in the CHECK itself was also wrong by
   conjugation (the averager identity is ρ(h)P_s = ω^{+s·c(h)}P_s).
   With both fixed: idempotency 1e-15-exact, semi-invariance exact on all
   24 elements, ranks (0, 1, 1).
2. **A4a registered expectation FAILED:** the V-density does NOT
   plateau — it decays through the whole chart (slope −1.881, log-log
   R² = 0.9998; the kernel localizes onto the framing).  The B′ envelope
   was repaired, disclosed, to the core-DEVIATION form
   E_core = E/(tail power fit) → 1 in the tail.  E_core(0.08) = 0.001:
   the resolution SUPPRESSES the deep core relative to the flat tower —
   the direction matters and is reported, not assumed.
3. **THE MATERIAL ONE — channel-class correction:** the registration
   named the cached raw pair Grams `Qsh` as the Gram-class channel.  The
   first run used them and reproduced EXACTLY the framing-tail
   contamination gate 448's control flagged (the framed-arm diagonal
   inflates the raw B-channel; the CA integral even *shrank* with domain
   growth — the R^{-4} normalization exposing the pathology).  The
   committed CLEAN Gram-class channel is g.451's primary integrand,
   ρ_F(r)·q̂_ab(r) — flux density × per-shell-normalized mixing, both
   committed.  Corrected accordingly; the curvature class uses the
   cached per-shell X̂ channel norms.

**The overlap table (corrected run):**

| model | class | R_int | I₀₁ | I₀₂ | I₁₁ = I₂₂ | R1_cap | R2_cap |
|---|---|---|---:|---:|---:|---:|---:|
| A | gram | 1.5 | 2.531 | 5.290 | 1.472 | 0.3764 | 0.4784 |
| **A** | **gram** | **2.0** | **1.768** | **3.040** | **0.796** | **0.3310** | **0.5816** |
| A | gram | 3.0 | 1.277 | 1.638 | 0.543 | 0.3724 | 0.7795 |
| A | curv | 1.5 | 0.167 | 0.231 | 0.098 | 0.4898 | 0.7217 |
| A | curv | 2.0 | 0.094 | 0.087 | 0.052 | 0.5727 | 0.9265 |
| A | curv | 3.0 | 0.032 | 0.018 | 0.014 | 0.5534 | 0.5799 |
| B′ | gram | 1.5 | 0.118 | 0.233 | 0.088 | 0.4998 | 0.5088 |
| B′ | gram | 2.0 | 0.184 | 0.281 | 0.107 | 0.4608 | 0.6558 |
| B′ | gram | 3.0 | 0.390 | 0.447 | 0.212 | 0.5074 | 0.8716 |
| B′ | curv | 1.5 | 0.0078 | 0.0082 | 0.0054 | 0.6786 | 0.9594 |
| B′ | curv | 2.0 | 0.0087 | 0.0047 | 0.0069 | 1.0331 | 0.5378 |
| B′ | curv | 3.0 | 0.0063 | 0.0013 | 0.0048 | 1.2766 | 0.2091 |

Standing structural results: **I₁₁ = I₂₂ identically** (same BC channel ×
pair-degenerate collar modes and moments — g.579/580's "diagonals paired"
DERIVED at kernel level); the bridge split is nontrivial in every branch
with **I₀₁ < I₀₂ (AB < CA), the same orientation as the committed
core449 proxy**; the deep-core integrand fraction ≤ 0.3% (the tower model
is evaluated where it is valid); angular constant κ = 1.0793.

Primary-branch cap ratios: **R1_cap = 0.3310, R2_cap = 0.5816** — the
island wants (≈1.66 before the fork, 0.69–0.80).  Adjudication is stage
3's (gate 583), registered before this run.
