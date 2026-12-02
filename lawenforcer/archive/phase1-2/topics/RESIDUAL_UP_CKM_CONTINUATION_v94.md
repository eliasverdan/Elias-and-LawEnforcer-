# Continuation prompt — close the residual-up CKM rotation (off-diagonal flavour)

The v94 paper is our research programme: a derivation of the Standard Model from the bundle
Y^14 -> X^4 of Lorentzian metrics. Monolith: `<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(367 pp, inline `thebibliography` — build with `pdflatex` x2, no bibtex). Scripts in `v94/scripts/`
(numbered; next free number is 171). Keep the programme's A/B/C layer discipline and its honest
forward-vs-anchored partition; prefer theorem-proof + numerical verify-scripts; acknowledge gaps plainly.

## What is now CLOSED (verified sound this session)
- **Diagonal up-sector m_c/m_u is forward.** `m_c/m_u = e^{S_eff,clean} * (F_Y/sqrt2) = 595.0904 in [548,628]`,
  with `S_eff,clean = 5.262354 = (1/2)(ln 206.8 + ln 180)` from the lepton (m_mu/m_e) and GJ-corrected
  down (9*m_s/m_d) anchors, and the bridge `F_Y/sqrt2 = exp(Delta S_Y)`, `Delta S_Y = 1.126358896955`
  a GEOMETRIC Y^14 heat-kernel determinant computed in scripts 38-42/58 (`y14_delta()`: T* Dirac KK
  sums `d_tstar_dirac(k)`, eigenvalues `(k+1.5)^2`, Haar Beta-integrals `integral_sin_coshalf`; NO
  observed-mass input). This promotes the old fitted `F_CKM = exp(1.12)` to an audit-level forward
  closure (the geometric 1.1264 vs the empirical up-clean gap 1.1144, ~1% over, lands in the window).
  F_CKM is recast everywhere as historical notation.
- **Leading Schur-A4 CKM/PMNS texture is forward:** theta_d^12 = arctan sqrt(m_d/m_s) (GST, single-
  instanton), the A4 cell factor exp(1/12), sin^2 theta_13 = (1/2) sin^2 theta_d, theta_23 maximal,
  inverted neutrino ordering with m3~0, sin^2 theta_12 = (1/3) e^{-1/12} = 0.307 (conditional on the
  A4-symmetric lifting direction).

## The OPEN target: the exact residual-up rotation theta_u (off-diagonal CKM)
The natural inverse-primitive-A4-cell candidate is
```
theta_u^A4 = theta_d * e^{-1/12} / 12 = 0.016198938975
|V_us| = sin(theta_d + theta_u) = 0.225522429748   (obs ~0.2257)
|V_ub| = theta_d^2 / 12 = 0.003719947395            (obs ~0.0038)
```
It is numerically viable (lands on the data) but **NOT derived**.

## The no-go to break (scripts 168-170, all PASS, verified)
The existing **single-rho_3 T\* exact-map projector family cannot supply the required branch selector**
for this inverse-A4 cell: the charged-conjugate instanton profile forms are identical to relative defect
`5.9e-16` despite nonzero cross support — there is no parity-odd selector to produce the inverse cell
(script 169: "forbidden by the T*/Y14 sector algebra"; script 170: "existing T* rho_3 projector family
gives no residual-up inverse cell"). So theta_u is currently target-fed.

## Task
Find the geometric mechanism that supplies the inverse-A4 projector / parity-odd branch selector for
theta_u — or sharpen the no-go. Test adversarially (build verify-scripts, prove or disprove each):
1. **Multi-rho T\* operators** beyond the single rho_3: does the full T* irrep set (the affine-E6 McKay
   quiver, scripts 114/121) give an off-diagonal map with the inverse-cell structure?
2. **A genuinely parity-odd insertion** — the APS eta-phase, the (7,7) Majorana-Weyl reality, or a
   Chern-Simons-odd term. KEY HYPOTHESIS TO TEST: is the theta_u branch selector the SAME missing
   parity-odd object as the GJ-9 magnitude (rem:GJ-status flags exactly "only a parity-odd insertion
   could change the overlap from sqrt2 to 9, and none is derived")? If one parity-odd insertion closes
   both theta_u and GJ-9, that is the prize.
3. **Off-diagonal Y^14 determinant**: the diagonal Y^14 bridge closed m_c/m_u; does the off-diagonal
   Y^14 heat-kernel give the e^{-1/12}/12 factor?
4. **Gravitational-instanton zero-mode overlap** (scripts 142-147): the inter-generation overlap is
   proven Z3-degenerate (cancels); theta_u needs the NON-degenerate (parity-odd) piece. Compute it.

Deliverable: either close theta_u forward (a derived projector giving the inverse-A4 cell) or a sharper
no-go that certifies which T*/Y14 operator classes are excluded. Update sec:CKM-structure,
rem:CKM-split, and the prediction tables; keep the forward/target-fed labelling honest.

## Cleanup items found during verification (minor, presentation only — fix in passing)
- Displayed equations `e^{5.26}(F_Y/sqrt2)=595.090439834897` (lines ~22643, ~22920): literally
  `e^{5.26}*3.0844 = 593.69 != 595.09`; the exact exponent is `S_eff,clean = 5.262354`. Write
  `e^{5.2624}` (or "approx") so the 12-digit RHS actually computes.
- Prediction table (line ~7866): `e^{5.26} x F_Y = 595.090` — but the prose (line ~22639) defines
  `F_Y = 4.361` (and `F_Y/sqrt2 = 3.0844`). As written `e^{5.26} x 4.361 = 839`. Change `F_Y` to
  `F_Y/sqrt2` in the table to match the prose convention.
- Scripts 168-170 are cited by bare number ("Scripts 168--170"); the rest of the paper cites
  `\textsf{NNN_name.py}`. Match the convention.

## Verification status (so the new session can trust the closed parts)
Checked this session: F_Y bridge is genuinely geometric (no 588 input) and lands in window; theta_u
arithmetic and the 168-170 no-go reproduce; F_CKM fully recast historical; monolith compiles 2-pass
with 0 undefined references / 0 rerun warnings; 140 script citations, 0 dangling. The only issues are
the three minor notation/presentation slips above.

## Relevant files
- Monolith flavour sections: `sec:CKM-structure` (~26500+), `rem:mass-hierarchy-status` (~22341),
  `rem:GJ-status` (~22763), `sec:neutrino-masses` (~25747), `rem:CKM-split`/`rem:solar-angle`.
- Scripts: 32-34 (branch factor sqrt2), 38-42/58 (Y^14 determinant bridge, `y14_delta()`),
  49-54 (rho_3 T* off-diagonal maps), 142-147 (gravitational-instanton overlaps),
  168-170 (the no-go to break). Distributable: `v94/metric_bundle_SM.zip`.
