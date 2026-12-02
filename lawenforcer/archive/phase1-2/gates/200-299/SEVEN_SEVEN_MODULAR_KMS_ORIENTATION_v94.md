# SC244 — KMS/statistics rigidity of the orientation on the compact branch

Date: 2026-07-15  
Status: Task 5 (KMS ⟹ orientation) resolved NEGATIVELY, with a localization theorem: no compact-branch statistical structure — thermal KMS, graded/(−1)^F KMS, per-mode measure bookkeeping, or positivity bounds — can produce the committed orientation; the flip is one global sector-ratio bit, and stability (sc.233/237) remains its only, now provably non-redundant, selector  
Verification: `scripts/244_kms_orientation_rigidity.py` (54/54)

## Question

`rem:orientation-status`: the committed one-loop vacuum assembly is
`V_CW = ½[73 f_spin − 8 f_vec] = +977/1944` (fermion +, gauge −;
`D_CW = e^{−V} = 0.605 < 1`), while the raw Euclidean statistics
orientation (+½ log det bosons, −½ log det fermions) gives exactly the
negative, `−977/1944` (`D = 1.653 > 1`).  Scripts 233/237 select the
committed orientation by stability (disjoint Hessian windows, derived
`r = 25/106` in the committed window only).  Remainder (a) left open the
microscopic derivation: "which power of the fermionic modulus enters the
physical measure."  Task 5 asked whether the KMS condition of the physical
weight on the compact branch supplies it.

## 1. Ordinary thermal KMS gives the RAW orientation (exact)

One-mode models in rational arithmetic: KMS cyclicity
`ω(a†σ_{iβ}(a)) = ω(aa†)` exact; Matsubara boundary conditions
`G_F(τ−β) = −G_F(τ)` (antiperiodic) and `G_B(τ−β) = +G_B(τ)` (periodic)
exact in ℚ(x,y).  At `T → 0` the per-mode zero-point coefficients are
`+½` (boson) and `−½` (fermion) — verified as exact limits — so the
canonical relative-tower assembly on the committed kernels is

\[
\Delta\Gamma_{\rm KMS}
 = \tfrac12\bigl[8f_{\rm vec} - 73 f_{\rm spin}\bigr]
 = -\frac{977}{1944},
\]

the **raw** orientation.  Since `r = 25/106 > 2/11` (margin 275/212) and
`25/106 > 1/11` (margin 275/106), the raw orientation is
stability-excluded (sc.233, upgraded to the physical level by sc.237).
**Hypothesis (B) in its simple form is refuted: compact-branch KMS does
not reproduce the committed orientation — it reproduces the excluded
one.**

## 2. The graded/(−1)^F (super-KMS) pairing does not rescue it (exact)

Exactly, per fermion mode: `Z_F = E(1+x)` and `Z_F^{gr} = E(1−x)` with
`E = e^{βω/2}`, `x = E^{−2}`: the grading flips the excitation sum
`1+x → 1−x` but **not** the zero-point prefactor, and the committed
Bernoulli/Casimir kernels are zero-point objects.  At `T → 0` the thermal
and graded pairings coincide on the orientation (both give raw; verified
as exact limits).  No compact-branch statistical pairing produces the
committed sign.

## 3. The per-mode measure cannot carry the flip (exact + contour)

* Berezin/Pfaffian: complex fermion pair integrates to `λ^{+1}`;
  `Pf(A)² = det(A)` exact for a rational Majorana block — fermionic
  modulus power `+½` per real dimension.  Bosonic Gaussian: `−½`.
* GHP rotation of a negative direction (`x = e^{iπ/4}u` contour for the
  wrong-sign mode): the integral is `e^{iπ/4}\sqrt{2π/λ}` — the rotation
  contributes **only the forced phase** (sc.206-compatible); the modulus
  exponent is unchanged (verified to 1e-8 at two λ; Grassmann phase
  rotations likewise leave `|Pf|` unchanged).

So remainder (a)'s literal question is answered: **the per-mode powers of
the modulus are statistics-fixed and rotation-invariant; they cannot be
flipped.**  Combined with `committed = −(raw)` (exact), the committed
orientation is equivalent to **one global inversion of the sector ratio**
— localized precisely at the flagged sign bracket of
`thm:Dvac-CW-identity`, not distributed over modes.

## 4. Positivity cannot decide the orientation (exact)

* A positive-definite sector-weight family on ℤ₃ can have a nontrivial
  sector exceeding the trivial one: `c = (1, −2/5, −2/5)` has Fourier
  values `(1/5, 7/5, 7/5) ≥ 0` (PSD) yet `Z_ω = 7/5 > Z_triv = 1/5`.
  KMS/GNS positivity alone therefore does **not** force `D ≤ 1`.
* The stronger hypothesis that would (`c_γ ≥ 0`, deck-projected kernel
  positivity — true for scalar heat kernels) **fails on the committed
  bundle content**: the equivariant vector kernel is `e_v = −2/9 < 0`
  (rem:vcw-exact-status).  Route closed.
* What positivity **does** fix is statistics itself: CCR quantization of
  the committed antisymmetric (sc.209 symplectic-class) pair has an exact
  negative-norm state (`‖b†0‖² = −1`), CAR is positive — the CAR/CCR
  split is KMS/positivity-derived, but it is orientation-neutral for the
  sector ratio.

## 5. What survives of hypothesis (B): one modular framework

The Gibbs weight on the compact branch satisfies exactly the sc.239
twisted-centralizer identity `Φ_h(KX − Xσ_{−i}(K)) = 0` (verified in
rational arithmetic on a three-level model).  The modular-anomaly arc
(sc.236–239) and the orientation question live in **one** weight/modular
framework — but the orientation is precisely the datum this framework
does not see: it is invariant under everything KMS structure varies.

Cross-links verified exactly: committed `V = 977/1944`,
`D_CW = 0.604973` (matches `rem:dvac-w4-numeric`); equivariant-kernel
assembly under the committed orientation `= 527/18 > 0` with numerator
`527 = 73·7 + 8·2` — the same 527 as the sc.232 parameter-free selection
constant (suppression also on the equivariant object).

## Verdict and programme consequence

1. **Task 5 fails in its optimistic form and closes with a rigidity
   theorem**: thermal KMS, graded KMS, per-mode measure bookkeeping, and
   positivity bounds are each either orientation-blind or produce the
   stability-excluded raw orientation.  The committed orientation cannot
   be derived from compact-branch statistics.
2. **The stability selection (sc.233/237) is epistemically upgraded**: it
   is not redundant with thermal statistics; among the available
   principles it is the unique selector of the committed orientation.
3. **Remainder (a) is sharpened, not closed**: reworded from "which power
   of the fermionic modulus" (answered — powers fixed, rotation-invariant)
   to "which of the two reciprocal sector-ratio assemblies the causal
   (7,7) measure produces" — one global ± bit at the
   `thm:Dvac-CW-identity` sign bracket, decidable (if at all) only on the
   causal side.
4. The walls stand unchanged; nothing downstream of `D_CW = 0.605`
   moves (the committed value is untouched — this script only maps which
   principles select it).

## Open

The causal-(7,7) derivation of the global sector-ratio bit (the sharpened
remainder (a)).  Candidate: the vacuum-sector calculus's Witten-complex
structure (the committed `D_tr` already uses the Morse Witten–Laplacian
with SUSY pairing, sc.106) suggests the physical vacuum ratio is a
graded-complex object rather than a thermal ensemble — but §2 shows
grading alone is insufficient at the zero-point level, so the mechanism,
if any, must involve the causal measure itself.
