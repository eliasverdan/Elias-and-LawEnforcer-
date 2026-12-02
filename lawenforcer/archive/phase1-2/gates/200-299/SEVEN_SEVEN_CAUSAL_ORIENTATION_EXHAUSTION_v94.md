# SC245 — The orientation bit is not in the causal measure: exhaustion and closure by identification

Date: 2026-07-15  
Status: the causal-side question of SC244 is CLOSED — the committed Feynman/causal relative determinant fixes the modulus and provably cannot fix the exponent sign; with all measure-side sources exhausted, the orientation bit is identified as one bit of the already-named (S) stationary-phase principle; remainder (a) of `rem:orientation-status` closes with no growth of the input ledger  
Verification: `scripts/245_causal_orientation_exhaustion.py` (32/32)

## Question

SC244 reduced the committed orientation (fermion +, gauge −;
`V_CW = +977/1944`, `D_CW = 0.605 < 1`) to one global sector-ratio bit
that no compact-branch statistical structure can produce, and referred it
to the causal side.  The committed causal object is the relative
determinant bridge (`thm:lorentzian-causal-relative-determinant-measure`):

\[
\log\Sdet_{F,\rm rel}\mathcal O_W
= -\operatorname*{FP}_{\epsilon\downarrow0}\int_0^\infty\frac{ds}{s}
  e^{-\epsilon s}\,
  \Str'_{\rm rel}\bigl(e^{-is(\mathcal O_W-i0)}-e^{-is(\mathcal O_0-i0)}\bigr)_{\rm loc\text{-}sub},
\qquad
\bigl|\Sdet_{F,\rm rel}\bigr|=\bigl|\Sdet_{\zeta,\rm APS,rel}\bigr|.
\]

Does this formula produce the bit?

## 1. Per-mode evaluation of the Feynman proper-time integral (exact)

The per-mode content is a complex Frullani integral,
`∫₀^∞ (ds/s)(e^{−(ε+ia)s} − e^{−(ε+ib)s}) = log((ε+ib)/(ε+ia))`
(verified numerically to 1e-9 at three parameter sets against the closed
form; the ε→0 limit is then exact mathematics on the closed form).

* **Bosonic (second-order, same-side) relative pair**: the limit is
  `log(b/a)` — REAL.  The absolute single mode carries the Feynman phase
  `+iπ/2` (sc.199-compatible), but it **cancels in the relative object**.
* **First-order fermionic ± pair** (the Dirac-block contour lemma, the
  fermionic analogue of the sc.199 value lift): the pair content is
  `log(ε²+b²)`, REAL for *every* ε — no phase at all for paired spectrum;
  relative pairs give `2 log(b/a)`.  A single sign-flipped (unpaired) mode
  contributes exactly `−iπ` at **unchanged modulus**: the entire phase
  content of the first-order block is the η/Chern–Simons ledger, exactly
  as the committed theorem asserts.
* **Prescription rigidity**: the anti-Feynman (+i0) prescription
  conjugates every phase and leaves every modulus fixed (exact).
* **GHP/sectorial rotation blindness**: a common ray rotation `e^{iθ}` of
  both sectors' spectra cancels exactly in the relative content (two θ
  values, 1e-9).

## 2. Graded assembly: the causal formula yields the RAW orientation

With the standard BV/BRST `Str'` grading (bosons even, physical fermions
odd), the real per-mode contents assemble the committed kernels to

\[
\Delta\Gamma_{\rm causal}
= \tfrac12\bigl[8f_{\rm vec}-73f_{\rm spin}\bigr]
= -\frac{977}{1944}
\quad(\text{exact}),
\]

the **raw** orientation — while confirming the committed modulus identity
`|Sdet_F,rel| = |Sdet_ζ,APS,rel|` at the mode level (all relative contents
real).  The causal measure fixes the modulus; it does not, and cannot, fix
the exponent sign.  Any regrading of `Str'` that would produce the
committed sign is definitionally equivalent to putting the bit in by hand
— the (S) selection restated, not an independent derivation.

## 3. Exhaustion of the remaining causal-side sign sources

| candidate source | status |
|---|---|
| unpaired spectral flow | committed `sf_unp = 0` (eq:no-unpaired-spectral-flow) |
| η / CS / mod-2πi phases | unimodular; committed η ledger real rational (167/144, −25/144) — cannot touch a modulus |
| collective/Jacobian factors (`J_W`, `Vol M_W`, `D_tr`) | outside the flat-Wilson `V_CW` block by `thm:Dvac-CW-identity`'s own scoping |
| iε prescription choice | modulus prescription-rigid (§1) |
| GHP/sector rotation | rotation-blind (§1; extends sc.244 Part C) |
| local counterterm (loc-sub) freedom | additive shifts from the *fixed* committed ledger; cannot invert a functional dependence |

## 4. Closure by identification

`committed = −(raw)` exactly.  Across
**{compact-branch statistics (sc.244), per-mode measure (sc.244), causal
proper-time (sc.245), positivity (sc.244)}** every structure is either
orientation-blind or produces the stability-excluded raw sign.  The unique
selector of the committed orientation is the (S)
stationary-phase/no-negative-mode principle: sc.233's disjoint windows with
derived `r = 25/106` (margins 275/212 against the committed threshold,
275/106 against the raw one — re-verified exact), upgraded to the physical
level by sc.237.

> **The orientation bit ≡ one bit of the (S) principle.**  Remainder (a)
> of `rem:orientation-status` closes by identification: there is no
> missing microscopic measure datum to find.  The causal-determinant
> theorem's own scoping — "fixes the modulus, not the exponent sign" — is
> confirmed per mode and completed: **modulus = measure, sign = (S).**

Since (S) is already a named input of the committed fixed point (sc.233
de-anchoring), the input ledger does not grow.  Nothing downstream of
`D_CW = 0.604973` moves.

This also **discharges the standing "Dvac-CW-identity sign bracket"
erratum flag** (sc.230–233): the tension between the Gaussian formula in
the proof of `thm:Dvac-CW-identity` and the committed assembly is now a
documented theorem-level fact — the identity holds with `Γ⁽¹⁾` read as the
(S)-oriented functional, whose relation to the naive BV normalization is
the global reciprocal, provably unbridgeable by any committed measure
structure and fixed by (S).

## Scope

Model level (per-mode/tower assembly), matching the level at which the
fork was posed.  The positive by-product stands independently: the
first-order fermionic contour lemma (§1) is the Dirac-block analogue of
the sc.199 bosonic value lift — phase = η ledger, modulus = Euclidean —
and is a missing piece of the (7,7) fermion-sector value lift now supplied
at model level.
