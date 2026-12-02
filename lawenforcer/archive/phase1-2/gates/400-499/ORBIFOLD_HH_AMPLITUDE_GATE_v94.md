# The orbifold Hartle–Hawking amplitude gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 454 — 2026-08-04 (boundary programme Gate D)**
**Certificate:** `scripts/454_orbifold_hh_amplitude.py`
**Consumes:** gate 437 (no free T* action on S⁴; the orbifold saddle with
two B⁴/T* cone points; the withdrawn smooth-saddle selection), gate 436
(additive-shift cancellation; eta = phase; the then-missing real weight),
gate 452 (the torsion triple = the real weight, now delivered), gates
430–433 (ℓ_cc not fixable — NOT re-litigated), gate 443 (CMB silence).

## 1. Declared computation and scope

The RELATIVE no-boundary weight between Σ = S³ (smooth S⁴ saddle) and
Σ = S³/T* (the gate-437 orbifold saddle, two isolated B⁴/T* cone
points), assembled from:

- **Volume layer (exact):** S_E-volume parts; the orbifold inherits
  1/24 of the S⁴ volume term.  With the observed
  ρ_CC ≈ 4×10⁻⁴⁷ GeV⁴: |S_E[S⁴]| = 12π²M_Pl⁴/ρ_CC ≈ 6.6×10¹²⁴, so
  ΔS_vol = |S_E[S⁴]|·(1 − 1/24) ≈ 6.35×10¹²⁴.
- **Determinant layer (computed here, declared proxy scope):** the
  MINIMAL-scalar Laplacian log-determinant on the S⁴/T* orbifold vs
  (1/24-normalized) S⁴, via exact orbifold multiplicities
  m_Γ(L) = (1/24)Σ_γ χ_L(γ) (suspension action: γ rotates R⁴ by
  (α, α), fixes the polar axis; generating function
  (1−t²)/[(1−te^{iα})²(1−te^{−iα})²(1−t)]), the 452-class
  degree-3/period-12 decomposition, and Hurwitz ζ'(0).  The full
  graviton+ghost determinant is scheme-heavy and OUT OF SCOPE — the
  layer's role is to QUANTIFY the O(1)–O(10²) claim, not to decide
  (the volume layer decides).
- **Boundary-invariant layer (from gate 452):** torsion weight
  ln T(χ) ∈ {ln(3/2), conv-dep} — O(1); eta = phase (gate 436).

## 2. Declared adjudication structure (the two-reading theorem)

- **Reading 1 (committed smooth-Lorentzian):** the T* topology has NO
  no-boundary saddle at all (gate 437) ⟹ it receives no semiclassical
  weight; S³ is selected trivially (or T* is simply outside the
  measure's support — either way not selected).
- **Reading 2 (orbifold-admitting extension, declared):** the orbifold
  saddle is admitted; the volume layer prefers S³ by
  exp(+6.35×10¹²⁴), and the computed determinant/torsion layers are
  bounded by O(10²) in the exponent ⟹ cannot compete; S³ selected
  robustly.

**Target theorem:** on EVERY admissible reading, Σ_cosm = S³ dominates
⟹ the gate-437 withdrawal (which was of the smooth-saddle DERIVATION,
and stands) is superseded by a two-reading REINSTATEMENT of the
conclusion, conditional exactly on: the no-boundary measure applies to
spatial topology (the committed rem:cc-HH-magnitude framework), and the
spherical-family comparison (T³/hyperbolic negatives carried from the
committed record).

**Decoration corollary (declared):** T(χ₁) = T(χ₂) and η₁ = η₂ ⟹ the
no-boundary weight CANNOT select the flat deck decoration ⟹ the Wilson
datum (I3) remains an input — consistency with its committed
irreducibility, and a clean division of labor: the state selects
geometry, not the discrete gauge datum.

**Declared checks:** exact S⁴ multiplicity regression
((L+1)(L+2)(2L+3)/6); orbifold multiplicities non-negative integers;
poly/period decomposition round-trip; the determinant layer's magnitude
bound; the volume-dominance ratio; the two-reading assembly; the
decoration degeneracy; consistency with gate 443 (S³ ⟹ no matched
circles ⟹ the CMB-silence verdict is what selection predicts).

**Exits:** (a) all pass ⟹ Σ_cosm = S³ reinstated at gate level
(conditional as stated); predictions row 12 update proposed.  (b) the
determinant layer unexpectedly reaches volume-competitive size (it
cannot, at 10² vs 10¹²⁴ — but the check is honest) ⟹ report and stop.

*(Everything above this line was written before the script was run.)*

---

## 3. Continuation audit and exact fixed-point layer

The first run of script 454 reported 10/10 and exit (a).  The continuation
audit found that two implications in the preregistered adjudication were
stronger than their inputs:

1. Gate 437 excludes the **displayed free quotient** S⁴/T*.  It does not
   prove that no other smooth filling or resolved saddle with boundary
   S³/T* exists.  Indeed gate 437 explicitly leaves the orbifold/ALE-resolved
   relative cap amplitude open.  “The quotient saddle fails” therefore
   cannot be promoted to “the topology has no saddle and is unweighted.”
2. A minimal-scalar determinant is not a bound on the omitted graviton,
   ghost, conformal-mode, resolution, zero-mode and localized-counterterm
   sectors.  The ad hoc “+10 slop” in the first run had no theorem behind it
   and has been removed.

The repaired certificate adds the workplan’s missing exact cone calculation.
For the non-identity T* classes

| tangent angle α | multiplicity | det(I−g) on R⁴ |
|---:|---:|---:|
| π | 1 | 16 |
| π/2 | 6 | 4 |
| π/3 | 8 | 1 |
| 2π/3 | 8 | 9 |

the suspension has two fixed poles.  Thus the leading minimal-scalar cone
coefficient is the exact image sum

\[
 a^{\rm cone}_0
 =\frac{2}{24}\sum_{g\ne1}\frac{1}{\det(I-g)}
 =\frac{1505}{1728}.
\]

The exact non-identity character defect is degree 2/period 12.  Hurwitz
regularization of its first spectral moments gives

\[
 (a^{\rm cone}_0,a^{\rm cone}_1,a^{\rm cone}_2)
 =\left(\frac{1505}{1728},\frac{24689}{5184},
 \frac{626135}{20736}\right).
\]

The scalar determinant result itself is unchanged:

- m_orb(L) = 1,1,1,1,1,1,8,8,17,... is exact and integral;
- |ζ'_orb(0) − ζ'_S⁴(0)/24| = **1.425**
  (ζ'_orb = 1.405974, ζ'_S⁴ = −0.446957);
- ΔS_vol = **6.30×10¹²⁴** at the comparison value of ρ_CC;
- scalar determinant plus torsion contributes 1.83 in the exponent, about
  3×10¹²⁴ times smaller than the volume separation.

The repaired run is **15/15**.  That hierarchy is an exact statement about
the computed truncation, not a bound on the uncomputed amplitude.

## 4. Adjudication — exit (c), conditional positive / full gate open

**Conditional result.**  In the registered truncation

\[
 S_{\rm volume}+\log\det\Delta_{0,\rm scalar}+\log T,
\]

the S³ saddle is overwhelmingly preferred over the suspended S⁴/T* orbifold.
No computed scalar or torsion term comes remotely close to reversing the
volume preference.

**Gate-level result.**  The full relative orbifold Hartle–Hawking amplitude
has **not** been assembled.  The graviton–ghost complex, conformal negative
mode and contour, resolved-cone contribution, zero modes, and allowed
localized counterterms remain outside the certificate.  Consequently:

- the proposed two-reading theorem is **withdrawn**;
- Σ_cosm remains an **underived independent global datum**;
- gate 437’s withdrawal of the old S³-selection claim remains in force;
- predictions row 12 keeps its OPEN topology status;
- the scalar fixed-point/determinant computation is a completed input to a
  future full amplitude, not a topology-selection theorem.

**Decoration corollary, restricted to computed invariants.**  Since
T(χ₁)=T(χ₂) and η₁=η₂, the torsion/eta layer cannot choose between the two
primitive flat deck decorations.  This does not assert that every omitted
bulk or localized sector is decoration-blind.

**CMB consistency.**  The conditional S³ preference is compatible with gate
443’s silence.  The still-open global T* branch is also CMB-silent throughout
the allowed-curvature band, so CMB silence does not supply the missing
selection theorem.

## 5. Exact remaining calculation

To close Gate D rather than merely its scalar fixed-point layer, construct the
gauge-fixed spin-2/ghost equivariant heat kernels on the two B⁴/T* cones,
specify the conformal-mode contour and zero-mode measure, match the allowed
localized counterterms to Gate C’s census, and compare either the resolved
E₆ cap or a declared orbifold renormalization prescription.  Only that object
can license a change to Σ_cosm in the prediction ledger or monolith.

Next free script at the Gate-454 close: 455 (executed below).

---

## Postscript — gate 455 graviton–ghost obstruction

Script 455 executed the leading gauge-fixed gravitational fixed-point layer
(22/22).  The exact two-cone coefficient is

\[
C_{\rm gh}=-1543/1728\ne0,
\]

and remains nonzero when the conformal-trace magnitude is removed.  It
therefore requires a topology-selective finite point coupling c_T*(μ), not
fixed by Gate C’s smooth/global S-VI entry.  This upgrades the present OPEN
verdict from “finite graviton determinant uncomputed” to a **structural
matching obstruction**: the determinant cannot become parameter-free until a
smooth-resolution or UV prescription fixes c_T*.  The recommended next gate
is the negative-E₆ resolved-cap matching calculation (script 456), not the
remaining finite orbifold spectrum.

---

## Postscript — gate 456 terminal matching verdict

The negative-(E_6) cap test is complete (29/29).  Its controlled shrinking
limit retains the universal (167\pi^2/3) curvature energy, but the finite
coefficient matching that constant to the orbifold point term is
scheme-dependent and is not supplied by the committed record.  Therefore
Gate D closes negative for parameter-free Σ_cosm selection at the current
framework level.  The conditional ordinary-matching preference reported
above remains a naturalness statement only, and prediction row 12 remains
OPEN.
