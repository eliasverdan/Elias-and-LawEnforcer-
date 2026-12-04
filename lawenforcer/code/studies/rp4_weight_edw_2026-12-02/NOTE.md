# Scoping EDW — the weight of RP⁴ with left–right content (2 Dec 2026)

Status: protocol frozen (`EDW_FREEZE_WITNESS.txt`: prefix dda3ff9b…2a5c, script 749bde8d…4c01; two control-stage
fixes before the freeze, disclosed there), run once (`edw_run1_output.txt`: 18 PASS, 1 FAIL; `edw_output.json`).
**Refereed post-run: ACCEPT WITH CORRECTIONS (2 MUST, 4 SHOULD, 6 MINOR; `referee_edw.txt`). `DISPOSITIONS_EDW.txt` takes precedence; corrections applied below.** No pre-freeze referee. Nothing outside this folder edited; nothing committed.
Asked by the author ("continue"): the first open item of DISPOSITIONS_EDS.

## Question
On RP⁴, Peacock–Hall find that the Standard Model weight is ∝ cos(π(45 + ℓ − 2K)/16) with a CP-type reflection. So RP⁴
drops out for one counterterm class iff an odd number ℓ of right-handed neutrinos is light. What is the weight
when the reflection is our P (the left–right exchange)?

## Results

| Item | Prediction | Outcome |
|---|---|---|
| U1–U4 | Controls: η(s⁺) = −1/4; their Dirac phases −0.125, −0.25, 0 (×π); swap counts; same-structure pair m-independent | **Pass** (after two control-stage fixes, disclosed) |
| PRW1 | A pair swapped by P contributes no light phase (ν₊ − ν₋ = 0), for any N_gen and any light ν_R | **As registered, up to the regulator convention (M1)**: an SU(4) × SU(2)_D-invariant Dirac-type regulator gives (−1)^N_gen, i.e. K → K + 8N_gen, leaving K mod 8 unchanged [D + C] |
| PRW3a | Majorana masses from the P-even triplet contribute 0 at every mass | **As registered** [C, exact] |
| PRW3b | A Yukawa (Dirac) pair contributes F(m), rising monotonically from 0 to π/8 | **As registered** [C] |
| PRW2 | Sector P·z: light phase 1, heavy phase conjugated | **Light part as registered; heavy part FAILED as scripted** (regulator-only reversal); the registered all-mass reversal would give −F. Neither reading is meaningful alone (M2) |
| PRW4 | Weight = \|Pf\| cos(Σ F(m_j) + πK/8) | **Follows** [D, from the above] |

F(m)/π at m/H = 0, 0.05, 0.2, 0.5, 1, 2, 5, 20 is 0, 0.0053, 0.0210, 0.0504, 0.0876, 0.1188, 0.1250, 0.1250.
Cutoff stability is 2e-6.

**Correction to PRW2 [D].** Φ(m, −μ) = −Φ(−m, μ), since atan2(l, −x) = sign(l)π − atan2(l, x). So for a pair,
F_z(m) = ½[Φ(m, −μ) − Φ(−m, −μ)] = F(m). Reversing the regulator conjugates single-fermion phases but leaves a
(+m, −m) pair's phase unchanged. **Corrected (M2):** in sector P·z the constant masses come from other fields
(anti-Hermitian bidoublet, D_R − D_L). The sectors give the same *form*, |Pf| cos(ΣF(m_j) + πK/8), with an identical
light part. "The two sectors give the same weight" is withdrawn.

Closed form (referee): F(m) = (π/3)∫₀^m x(1 + x²)/sinh(πx) dx. It is monotone and independent of the regulator mass,
and F(∞) = π/8.

**Label: EDW-TRIVIAL (confirmed).**
- **Convention-free core:** with P as the reflection, ν is even, because the 16 Majoranas per family come in P-pairs.
- **The light-fermion phase is trivial up to a whole number of ℤ₁₆ units.** With one Pauli–Villars mass per Majorana it
  is exactly 1. With the invariant Dirac-type regulator it is (−1)^N_gen, which shifts K by 8N_gen.
- **With all fermions light on the saddle,** the weight is |Pf| cos(πK/8). It vanishes only for K ≡ 4 mod 8, with no
  condition on which right-handed neutrinos are light.
  - This assumes Peacock–Hall's ℤ₁₆ counterterm group; the group for the P-twisted Pati–Salam bundle has not been
    computed.
- **Masses:**
  - Triplet-only Majorana masses contribute nothing.
  - Yukawa masses near H move the phase continuously.
  - A pair carrying both a triplet mass M and a Dirac mass m contributes ½[Φ(M + m) − Φ(M − m)].
  - So with masses near H the weight vanishes only on a tuned set.

## Why, in one line (stronger form, referee)
A P-swapped pair on RP⁴ is one unconstrained field on S⁴, so η = 0 for every P-compatible connection, chiral gauge
elements included. In more detail:
P maps the (4,2,1) multiplet onto the (4̄,1,2) multiplet, so on Majorana fields it is block off-diagonal. Half the
combinations live on each Pin⁺ structure, and their phases cancel. With CP each Weyl fermion maps to itself, so all
16 per family sit on one structure. That is where Peacock–Hall's count ν = 45 + ℓ comes from.

## Caveats
- **Gauge invariance (M1).** Peacock–Hall's argument has two steps; for gauged P only the first is available here.
  - Step (a), that a gauge-invariant definition exists, comes from the gauged-parity scoping, and only at its
    "inferred" grade.
  - Step (b) fails, because the residual group acts chirally.
  - What the verdict needs is weaker: admissible regularisations differ by whole ℤ₁₆ units.
- Instanton sectors, non-constant Higgs profiles and where K1's saddle sits in field space are not treated. If the
  constant-field saddle is the P-symmetric origin, all fermions are massless there and the light case applies.
