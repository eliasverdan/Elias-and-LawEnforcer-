# A6 re-scoped rung executed: the exact seesaw entries close the proxy arc — the corner migrates, then dies on the first-row b-channel leak (v94)

**Gate 393 - 2026-07-31**
**Certificate:** `scripts/393_seesaw_pinned_mixing_pop.py` (8/8)
**Dependencies:** numpy only
**Follows:** gate 392 (d/e coupling + ladder re-scope), gates 390/391; model source: G369 `build()` (the exploratory branch's actual seesaw)

---

## The exact structure (S1–S3, machine-exact)

With M_R on the 2+1 support ([[a,0,0],[0,0,b],[0,b,0]], a, b complex)
and Y_ν = κ(H0 − 3F) = κG, the light matrix m ~ G M_R⁻¹ Gᵀ has exact
entries

```
m11 = −6xu/b      m12 = 9uv/b      m13 = xy/b
m22 = x²/a        m23 = −3(xu/a + vy/b)      m33 = 9u²/a
```

- **The diagonals have no b-channel**: E2 = k1·p, E3 = 9k1·r are exact —
  gate 392 B4's conjectured diagonal corrections are **corrected away**;
  the declared E-equalities were right all along.
- **The (2,3) entry obeys the exact two-sided phase envelope**
  3|T_a − T_b| ≤ o ≤ 3(T_a + T_b), T_a = k1√(pr), T_b = k2|vy| — the
  declared model was missing the lower edge.
- The reachable o-set over the weld window k2/k1 ∈ [1/9.19, 9.17] is
  closed-form (S3): the lower edge is 0 only when T_a/h lies inside the
  window.

## The three-step adjudication

1. **The envelope alone does not retire the branch (S4).** It kills the
   gate-392 corner at y ~ 0.1 (T_b ≥ 6.5 eV there, mismatch 4×10⁴ vs a
   weld span of 84), but the corner **migrates** to y ~ 1e-5…3e-4,
   where T_b can be dialled into the o-target inside the weld window:
   the block-only POP retains 6,872 grid survivors at s ≥ 0.9787
   (grid-max s = 1.0000; argmax y = 1.46e-5, p = 1.6e-14, r = 9.25e-9,
   o = 0.0845 eV). A coarser sweep's y-floor had hidden this region —
   caught and corrected within this gate.

2. **The closing mechanism is the first-row b-channel leak (S5).** The
   same 1/b that realises o = 3k2|vy| forces |m12| = 9k2√r·|v| =
   3o√r/y at the migrated corner (~1.7 eV at the argmax). Since
   Σ masses² = ‖m‖_F² exactly for complex symmetric matrices, the
   Frobenius-complete atmospheric band brings m11, m12, m13 into the
   constraint set in closed form — and the declared-proxy POP then has
   **zero valid points anywhere on the grid**: the pair-splitting proxy
   identification is jointly unsatisfiable with the exact entries. (So
   the model's actual ν phenomenology — the G367/368 fits — lives
   outside the declared proxies, through full-spectrum structure.)

3. **Exact spectral tier (S6).** Every one of the 6,872 corner
   survivors is realised exactly (b-phase chosen to attain its target
   o, full complex matrix built, masses from batched SVD): **0 pass
   the direct Δm²₂₁/Δm²₃₁ bands ×[0.5, 2]** — the corner is an
   artifact of the proxy truncation, not a model configuration.

**Verdict at C = 9, ν-block angle, grid grade: the observed-θ₂₃ window
is excluded on the declared-proxy arc — and, more importantly, the
proxy arc itself (gates 391 → 393) is now CLOSED**: any further
certificate work on the 2–3-block proxies would be work on a constraint
set the exact entries render vacuous.

## What this means for the certificate programme

The 391→392→393 sequence has converged on the correct formulation: the
decisive branch-retiring certificate must be **proxy-free** — the full
3×3 seesaw matrix (all six exact closed-form entries), direct Δm²
bands, and the mixing angle from realised spectra, over the
charged-constrained parameter space (the gate-392 D1/D2 layer carries
over unchanged). The S6 machinery of this gate (charged-mask prefilter
→ batched exact spectra) is precisely that sweep's engine; running it
over the full parameter grid (not just proxy-derived candidates), with
the b-phase as an explicit adversarial dimension, is **rung 394**.
Certificate grade then comes from interval cells + Weyl enclosures on
the realised matrix.

## Caveats (recorded, not absorbed)

- ν-block angle only: the charged-lepton left-rotation shifts
  sin²θ₂₃ by ~0.025 (G369) — must be carried as a window in rung 394.
- det-band sampled at 3 values; grid grade throughout.
- κ = 1 weld normalisation (regime (a), as declared in gates 390–392).
  The κ-free escape (G369's box had κ ∈ [1e-8, 1]) must be probed
  against the full-entry constraint set in rung 394 — the block-level
  analysis suggests a marginal k1 ~ O(1–100) eV family exists there at
  ~1.2× D1 margins; it is expected to die on the m12 leak like the
  weld-pinned corner, but that is a prediction, not a result.
