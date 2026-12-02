# The boundary torsion gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 452 — 2026-08-04 (boundary programme Gate B)**
**Certificate:** `scripts/452_boundary_torsion_invariants.py`
**Consumes:** the committed T* census/characters (scripts 443/448), the
gate-436 OPEN item (no real topology-measure weight), the gate-441
normalization fork, the gate-397 tower-zeta no-go (its one loophole),
the A-arc fingerprints (gates 449/451).

## 1. Declared computation

Ray–Singer analytic torsion of S³/Γ with flat unitary character ρ,
computed SPECTRALLY from the exact twisted spectra:
- functions: λ = n²−1 (n = N+1 ≥ 2), multiplicity
  m₀(n) = n·(1/|Γ|)Σ_γ ρ̄(γ)·sin(nα_γ)/sin(α_γ);
- co-exact 1-forms: λ = n² (n = k+1 ≥ 2), the two chiral families with
  left-factor characters sin((n∓1)α)/sin(α) and right dims (n±1);
- ζ'(0) via exact period-12 Dirichlet decompositions into Hurwitz
  zetas (Euler–Maclaurin implementation) + binomial (n²−1)^{−s}
  expansion; Richardson numerical s-derivative.

**Convention pin (declared):** the torsion combination
ln T = a·ζ'_{ce,1}(0) + b·ζ'₀(0) has its (a, b) fixed by the textbook
lens-space anchor |ln T(L(3,1), χ₁)| = ln 3 (Ray 1970), from the
candidate set (a,b) ∈ {(½, −1), (−½, 1)}.  The anchor is computed with
the SAME machinery (S³/ℤ₃) before T* is evaluated.  Internal check:
T(χ₁) = T(χ₂) (conjugate characters) must hold exactly.

## 2. Declared consumers and candidate lists

- **(i) Topology-measure weight (gate 436 OPEN):** the deliverable is
  the torsion triple {T(χ₀)|conv, T(χ₁), T(χ₂)} — the real determinant
  magnitudes gate 436 said do not exist in the record.  (χ₀ is not
  acyclic; its value is reported under the same formula and LABELED
  convention-dependent through the harmonic-metric factor.)
- **(ii) The 441 fork:** compare the torsion ratios
  {T₀/T₁, √(T₀/T₁), T₁/T₀} against the fork values {1, 167/25 = 6.68,
  25/167 = 0.1497}; tolerance 2% declared.  A third value = a third
  candidate normalization, reported as such.
- **(iii) V_CW test (the gate-397 loophole):** declared candidate list,
  fixed now: {ln T₁, ½ln T₁, ln T₁/ln 3, 1/ln T₁, T₁, 1/T₁} compared
  to 977/1944 = 0.5025720 at tolerance 1e-3.  Expectation: NO match
  (the honest prior); any match is flagged for adversarial scrutiny,
  not adopted.
- **(iv) A-arc fingerprint adjudication (structural):** conjugate
  equality T₁ = T₂ forces EVERY character-functional pair weight into a
  2+1 pattern with the (χ₁, χ₂) pair as the singlet.  The Gram
  fingerprint (gates 449/451) has BC — i.e. the (χ¹, χ²) pair — as the
  outlier; the curvature fingerprint has CA.  So the torsion side can
  only be concordant with the GRAM class.  Verified numerically
  (T₁ = T₂) and recorded as the independent-class adjudication the
  A-arc asked for: qualitative, not a magnitude claim.

## 3. Declared checks

Anchors: lens-space |ln T| = ln 3 (< 1e-4); conjugate equality
(< 1e-8 relative); trivial-character multiplicity regression against
script 443's Molien values at low levels; acyclicity m₀ = 0 at n = 1
for nontrivial ρ; machinery self-checks (Hurwitz E-M vs scipy where
valid; periodicity of coefficient arrays).

**Exits.** (a) anchors pass ⟹ the torsion triple is DERIVED and the
four consumer statements stand as computed; (b) anchor fails ⟹ the
machinery is wrong; fix only the implementation (the anchor value is
not negotiable), rerun; no consumer statement issued until it passes.

*(Everything above this line was written before the script was run.)*

---

## 4. Results (run of 2026-08-04; script 452, 12/12)

**Machinery certified:** Hurwitz E-M exact on ζ(2), ζ(−1); the
degree-2/period-12 polynomial decomposition (which correctly handles the
central −1 element — caught by the third-difference test on the first
run and repaired; the lens case was unaffected, having no central
element); round-trip exact; acyclicity and Molien anchors pass.

**Convention pin:** |ln T(L(3,1), χ₁)| = 1.09861229 = ln 3 to 8 decimals
— the Ray anchor hit exactly; (a, b) = (½, −1) frozen.

**THE TORSION TRIPLE OF S³/T*:**

| character | ζ'_ce(0) | ζ'₀(0) | ln T | T |
|---|---:|---:|---:|---:|
| χ₁ = χ₂ (exact to 4e-14) | −0.06589433 | −0.43841162 | 0.40546446 | **1.49999903 ≈ 3/2** |
| χ₀ (convention-dep.) | 0.21999237 | 1.40405600 | −1.29405982 | 0.274155 |

T(χ₁) = **3/2 to 1e-6** — consistent with an exact rational Reidemeister
value (numerical-derivative error class; the exactness claim is left at
"= 3/2 within 1e-6", not promoted to a theorem here).

**Consumer verdicts:**
- **C-i (topology-measure weight): DELIVERED.**  The gate-436 missing
  real determinant magnitude now exists: the torsion triple above is the
  Ray–Singer weight for the relative topology sum.  (Gate D's orbifold
  HH amplitude can now consume it.)
- **C-ii (441 fork): a THIRD value.**  T₀/T₁ = 0.1828, √(T₀/T₁) =
  0.4275, T₁/T₀ = 5.4713 — none within 2% of {1, 167/25, 25/167}.  The
  torsion-weighted carrier normalization is a distinct third candidate;
  the fork is NOT resolved by torsion, and the three-way structure
  (Haar 1 / η-weighted 6.68 / torsion 5.47-class) is recorded.
- **C-iii (V_CW loophole): NO MATCH**, as expected — none of the six
  declared candidates lands within 1e-3 of 977/1944.  The gate-397
  model-postulate status of V_CW survives its first test outside the
  tower-zeta family.
- **C-iv (fingerprint adjudication): the GRAM class is favored.**
  T₁ = T₂ (conjugation-forced) means every character-scalar boundary
  functional carries the 2+1 pair pattern with (χ¹, χ²) as the singlet
  — structurally concordant with the Gram fingerprint (BC outlier,
  gates 449/451) and unable to produce the curvature fingerprint's CA
  pattern.  Qualitative, independent-class evidence that the
  BC-dominant pattern is the physical one.

## 5. Standing

Gate B is COMPLETE: the boundary invariant layer is no longer
underived.  Deliverables: the torsion triple (topology-measure weight),
the three-way normalization structure, the extended V_CW no-go, and the
independent adjudication of the A-arc pattern toward the Gram
fingerprint.  Next consumers: Gate D (orbifold HH with the real weight)
and Gate C (the counterterm census, where the three-way normalization
enters the slot bookkeeping).

Next free script: 453.
