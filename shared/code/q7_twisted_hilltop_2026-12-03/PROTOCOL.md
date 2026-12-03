# Joint question 7: the twisted-hilltop start for a left–right-odd, low-scale inflaton

*Protocol frozen 2026-12-03, before any computation. Results are appended below the line at the end; the frozen part above it is not edited.*

## 1. Question

LawEnforcer's benchmark history K1 needs an inflaton outside his declared class (record: `lawenforcer/notes/vacuum_caveats_vc_note_2026-11-23.md`, DISPOSITIONS_VC F1; `lawenforcer/notes/inflation_higgs_ih_note_2026-11-24.md`). Its inflaton mass is fixed at m_φ = 1.35×10¹⁰ GeV by the leptogenesis fit. With ξ = 1/6 for every scalar, his light Higgs survives the last 60 e-folds only for H_inf ≤ H_max = 3.15×10⁹ GeV (Check IH). The rescue his record names is a small-field, hilltop-type inflaton with m_φ/H ≥ 4.3.

Hilltop inflatons usually have an initial-condition problem. On elliptic de Sitter a field twisted under the antipodal identification vanishes on the throat and starts at the top (IHC paper 3, Prop. 1). The reply's §4.1 found that the identification acts as left–right parity on the Pati–Salam fibre, so a left–right-odd scalar is twisted.

**Can a left–right-odd scalar with the twisted start be the hilltop inflaton K1 needs, meeting K1's constraints and the CMB?**

## 2. Setting

Setting I: the left–right-odd scalar φ is the only twisted field and the only inflaton, so the RP⁴ saddle sits at its top. Setting II, where IHC's own twisted inflaton also exists, is not tested here; it is listed in §7.

## 3. Model

Einstein frame, reduced Planck units (M = 2.435×10¹⁸ GeV = 1). The left–right swap makes the potential even in φ. The family is

  U(φ) = V₀ f(φ)²,  f = 1 + s (φ/μ)² − (1+s)(φ/μ)⁴,

with a zero-energy vacuum at φ = μ (as in both programmes: zero late vacuum energy). s < 0 adds a tachyonic quadratic term at the top, s = 0 is the pure quartic hilltop, and s > 0 makes φ = 0 a local minimum, with the maximum at φ²/μ² = s/(2(1+s)).

Curvature coupling, two cases: (a) ξ = 0; (b) ξ = 1/6 in LawEnforcer's convention (action −½ξφ²R; conformal; mass +12ξH² in de Sitter; IHC paper 3 writes the same coupling as ξ = −1/6). In case (b) the Jordan-frame potential above is mapped to the Einstein frame exactly: Ω² = 1 − ξφ², U_E = U/Ω⁴, dχ/dφ = √[(Ω² + 6ξ²φ²)]/Ω². This requires μ < √6 (Ω² > 0 on the whole roll).

## 4. Inputs

- m_φ = 1.35×10¹⁰ GeV at the vacuum (K1). H_max = 3.15×10⁹ GeV (Check IH, primary); 1.46×10¹⁰ GeV (Check IHR, k = 1 upper reading, secondary).
- T_RH = 5.617×10⁸ GeV (K1), matter-like reheating (w = 0), g* = g*s = 106.75 at reheating (SM count; Pati–Salam content would raise it, which moves N* by less than 0.2).
- A_s = 2.1×10⁻⁹, k* = 0.05 Mpc⁻¹, T₀ = 2.7255 K, g*s0 = 3.909.
- n_s: P-ACT-LB, 0.9743 ± 0.0034 (Louis et al. 2025; primary). Planck 2018, 0.9649 ± 0.0042 (secondary).

## 5. Method

For each (case, s, μ): solve the slow-roll background in the canonical field; end of inflation at ε = 1; N* from the reheating history (exact entropy bookkeeping, no fitting formula); n_s = 1 − 6ε + 2η and r = 16ε at N* (first-order slow roll; an estimate at the 10⁻³ level, adequate against windows of ±0.007). A_s fixes V₀; then H* = √(U*/3), m_φ from U″ at the vacuum. A point is *admissible* if m_φ = 1.35×10¹⁰ GeV can be met with H* ≤ H_max: since m_φ/H* is a pure number of the shape, this is m_φ/H* ≥ 1.35×10¹⁰/H_max.

Scan: s from −0.9 to +2 (fine near 0), μ from 0.05 to 2.4 (log grid), both cases.

## 6. Constraints and kills (pre-registered)

- C1 (K1): m_φ/H* ≥ 4.29 (primary) or ≥ 0.92 (secondary H_max).
- C2 (CMB): n_s within 2σ of P-ACT-LB, [0.9675, 0.9811] (primary); Planck 2σ, [0.9565, 0.9733] (secondary).
- C3 (twisted start). If φ = 0 is the top (s ≤ 0 in the Einstein frame), no odd O(4) saddle may branch off it: |U_E″(0)| < 4H₀² (Hackworth–Weinberg threshold, as in IHC paper 1 §5.2(iv) and paper 3 Prop. 1). If φ = 0 is a local minimum, the start needs a Hawking–Moss transition to the maximum; record B = 24π²(1/U(0) − 1/U(φ_max)); B > 10³ counts as stuck (C3 fails).
- C4: the classical roll from the edge of the diffusion region (|φ| where the quantum kick H/2π per e-fold equals the drift |U′|/3H²) to the end gives at least N* e-folds.

**Verdicts.** PASS if some point meets C1–C4 at the primary readings. PASS-SECONDARY if only with a secondary reading. FAIL if no point meets C1–C4 even at the secondary readings. For a PASS, report the fraction of the scanned s-range that passes at the best μ (a tuning measure).

## 7. Out of scope

Setting II (IHC's inflaton also present, sequential inflation); Mukhanov–Sasaki spectra; preheating details; the identity of the left–right-odd field in the Pati–Salam content (a declared singlet or a composite); domain walls after inflation (the sign of φ is chosen at the start, so walls lie outside the horizon if N_total ≫ N*; not checked).

---

## Results

*Appended 2026-12-03 after the run. Scripts: `q7_scan.py` (protocol s.5; log `q7_scan.log`), `q7_checks.py` (control and D1; log `q7_checks.log`). Deviations: `DEVIATIONS.txt` (D1). Not yet refereed.*

**Verdict: FAIL** (s.6), at both the primary and the secondary readings.

- **C2 fails for every shape.** Over 4480 shapes (573 inflate and reach N*), the highest spectral index is n_s = 0.9451 (case a, ξ = 0) and 0.9453 (case b, ξ = 1/6), against the lower 2σ edges 0.9675 (P-ACT-LB) and 0.9565 (Planck 2018). N* = 42–50 for these low-scale histories.
- **On K1's line it is worse.** With m_φ = 1.35×10¹⁰ GeV imposed exactly (D1), H* = 7×10⁶ to 9×10⁸ GeV, so C1 is met with room, but n_s ≤ 0.9336 (ξ = 0) and ≤ 0.6681 (ξ = 1/6).
- **Control.** The pure quartic hilltop reproduces n_s = 1 − 3/N* to four decimals (N* = 46.1–47.6).
- **C3.** Where φ = 0 is a local minimum (s > 0), the Hawking–Moss exponent is at least 1.8×10¹⁰ (ξ = 0) or 2.9×10⁸ (ξ = 1/6): the field never leaves, so the twisted start fails there. Where φ = 0 is the top, C3 holds in 250 (a) and 87 (b) shapes. C4 holds wherever N* is reached.

**Why.** The twisted start forces φ = 0 to be the start of the roll, so the curvature there is zero or negative. A tachyonic quadratic term reddens the spectrum relative to the pure quartic hilltop (1 − 3/N* ≈ 0.936 at N* ≈ 47); the freedom that blues it, a positive mass at φ = 0, makes φ = 0 a minimum the field cannot leave. With LawEnforcer's ξ = 1/6 the conformal term adds +2H² at the top, so the bare potential must be more tachyonic and the spectrum is redder still.

**Scope of the FAIL.** It holds for the frozen family (quadratic and quartic terms, zero-energy vacuum at μ ≤ 2.4, Setting I). A flatter top (higher powers, n_s → 1 − 2(p−1)/((p−2)N*)) or a plateau of Starobinsky type (n_s ≈ 1 − 2/N*) is bounded by about 1 − 2/N* ≈ 0.957 at these N*: at best at Planck's 2σ edge, and more than 5σ below P-ACT-LB. That bound is an estimate from the standard formulas, not part of the scan.
