# A6 endpoint: the κ-commitment adjudication — the weld pins M_R, not the Dirac Yukawa; the committed chain itself suppresses y_ν, and no band-level branch retirement exists (v94)

**Gate 395 - 2026-07-31**
**Certificate:** `scripts/395_kappa_commitment_adjudication.py` (6/6)
**Dependencies:** numpy only
**Answers:** gate 394's single remaining question; closes the A6 certified-bound programme.

---

## The question

Gate 394 split the pencil-branch verdict: with κ = 1 (ν-Dirac tied to
the shared pencil/charged normalisation) and weld-pinned M_R, zero
spectra fit the Δm² bands; with κ free, the branch fits the bands and
404 spectra reach the observed θ₂₃ window at k1 ∈ [0.364, 0.851] eV.
Does the committed weld pin κ?

## The answer, from the monolith's own text (anchors verified verbatim)

1. **The weld pins the Majorana side only.** The committed slaving
   chain — v_R slaved to R_3, M_KK = √135·e^{−57/4}Λ, and M_R
   "*independent of y_M* (the Yukawa cancels out)" — constrains M_R and
   says nothing about the Dirac normalisation
   (rem:BL-residual block, eq:MR-orb + Status paragraph).

2. **The committed chain itself suppresses the ν-Dirac Yukawa.** The
   seesaw-scale gap (orbifold M_R ~ 10¹⁰ GeV vs the 10¹⁴ GeV a
   PS-unified y_D ≈ 0.45 would need) is closed by the committed
   low-scale seesaw: "a brane-localised modified Dirac Yukawa
   y_D⁽³⁾ ~ 3×10⁻³ gives m_ν3 ≈ 0.054 eV at the 8% level"
   (SeesawLowScaleNote, Resolution 2); per-wavefunction ε^q suppression
   is "the rule used for the *Dirac* entries"; the y_D = y_t
   brane-breaking is named in the de-noting Status paragraph.
   Consistency check in-script: y_D²v²/(2M_KK) = 0.0486 eV ✓.

So **κ = 1 — the PS-unified y_ν = y_u reading implicitly declared in
gates 390–392 — is precisely the reading the committed record
abandons.** Gate 394's regime (b) is the committed-compatible one.

## The arithmetic (all windows re-derived in-script, not quoted)

Mapping the committed suppression onto the pencil
(κ·σ_max(H0−3F) = y_D⁽³⁾, σ_max ∈ [0.458, 2.08] over trace-carrying
configs) gives κ ∈ [1.4, 6.6]×10⁻³, i.e. **committed k1 ∈
[0.0029, 0.539] eV** — inside the branch's band-passing window
([0.05, 65.2] eV re-derived: 65,392 spectra) and overlapping the
observed-θ₂₃ window's k1 range ([0.364, 0.851] eV re-derived: 404
spectra) in its **upper edge [0.364, 0.539] eV**.

## The verdict — A6 closes

- The "retire outright" horn **closes negative**: under the committed
  normalisation there is **no band-level certificate that retires the
  pencil branch** — at the committed suppression the branch fits the ν
  bands, and the observed θ₂₃ window is reachable (marginally, at the
  extreme upper edge of the committed range — the marginality is now
  quantified).
- The branch's final empirical status is therefore the χ²-landscape
  verdict where G368/369 left it: best joint fit s23² = 0.204 with the
  observed value at −17.2σ; forcing maximality costs ×38 — an
  optimiser-landscape statement, not a certificate.
- **The monolith is unaffected**: the pencil is not a monolith claim
  (G370's correction), and the committed ν sector (eq:MR-texture /
  eq:mD-texture — different textures) stands separately.
- Further certificate work on this branch (interval cells, SDP) is not
  warranted: the formulation-level conclusion is that band-level
  retirement does not exist.

## The A6 arc, in one paragraph (gates 390–395)

390 built the trace-propagation layer; 391 the first SDP bound
(0.9997); 392 showed the d/e coupling exact but the proxy-POP corner
irreducible (s = 0.99999997 point) and re-scoped to the model
declaration; 393 derived the exact seesaw entries, killed the corner's
first life (o-envelope), found its migration, and closed the proxy arc
entirely (the proxies are unsatisfiable with the exact entries); 394
evaluated the branch proxy-free on 1.1M realised spectra and split the
verdict on κ; 395 resolved κ from the committed record. Net: the
certified-bound programme's decisive lesson is formulational — the
branch admits no band-level retirement under the committed
normalisation, and its tension with data is, and remains, the
χ²-landscape one.
