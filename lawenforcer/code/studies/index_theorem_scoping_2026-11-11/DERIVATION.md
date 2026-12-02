# How far a derivation goes: the rotated integral against the reduced Hamiltonian theory

*12 November 2026, forked side session, after `DET.md`. Argument and literature read; no new numerics. Not
refereed. Four dimensions, static spherical sector, one loop. Nothing outside this folder was changed, and nothing
was committed.*

> **Referee, 12 Nov** (`referee/REFEREE_DET_DERIVATION_2026-11-12.txt`; dispositions in
> `referee/DISPOSITIONS_DET_DERIVATION_2026-11-12.txt`). The reading of Louko–Whiting is accurate and the Lemma is
> a correct identity. **The Verdict does not follow and is withdrawn:** by the Lemma the one-loop value is the same
> on every convergent contour, so the only content is "the LMS criterion coincides with I″ > 0", which is the
> conjecture `PROOF.md` and `ADS2.md` prove on the stable side. This note is a consistency statement, not a
> derivation. Further: a contour never fails to converge, only a rule does, and the rotated directions carry a
> Jacobian phase i^k with k infinite, which is more than "a sign"; Louko–Whiting is flat-space only and is itself
> calibrated on the Euclidean semiclassical answer; "reject the same saddles" was unproved; `ADS2.md` is refereed,
> not unrefereed. `FIRST_PRINCIPLES.md` takes up the question again with these points applied. The text below is
> the side session's, unchanged.

## Verdict

**At one loop in this sector the rule is derived, in the following sense and no further.** The reduced
Hamiltonian theory of Louko and Whiting gives the partition function with no conformal-factor problem. Its
one-loop factor about a saddle, and the condition for that factor to exist, are exactly what the LMS-rotated
integral gives, for every α in the window. And at one loop a contour prescription contains nothing else that
could be compared.

It is not a derivation of the rotation from a Lorentzian integral over metrics, and it does not go beyond one loop
or beyond this sector.

| step | status |
|---|---|
| 1. First-principles answer: Louko–Whiting eq. (5.11) | from the literature; read (pp. 15–17, 21–22) |
| 2. One-loop content of any contour: convergence and a sign | elementary lemma, §2 |
| 3. LMS converges exactly when the reduced integral has a Gaussian peak | `PROOF.md` (refereed), `ADS2.md` (not refereed) |
| 4. LMS one-loop factor = reduced one-loop factor, up to a local factor | `DET.md` (not refereed) |
| 5. That local factor against the reduced theory's measure | the reduced theory leaves its measure free (LW p. 21), so there is nothing further to match |

## 1. The first-principles side

Louko and Whiting (gr-qc/9411017) reduce spherically symmetric gravity in a box to one canonical pair, the mass m
and its momentum, quantise it, continue the evolution operator to imaginary time, and take the trace. Their result
is their eq. (5.11):

> Z_ren(β) = (2/B) ∫ from 0 to B/2 of dm · exp[ −(1 − √(1 − 2m/B)) Bβ + 4π m² ].

B is the box radius. The exponent is minus York's reduced action. Three things matter here.

- **The integral runs over real m.** The one physical variable is never rotated. Nothing conformal appears,
  because the constraints were solved classically before quantising.
- **A saddle contributes a Gaussian factor iff the exponent has a maximum there**, that is iff I″ > 0, positive
  heat capacity. At a saddle with I″ < 0 the integrand has a minimum; the saddle is simply not a peak of the real
  integral.
- **Two inputs are not first-principles, by the authors' own account.** The boost parameter at the horizon is set
  to −2πi by requiring the Euclidean solution to be regular (their p. 16), and the measure in m is a choice of
  inner product: "the only truly quantum mechanical input … was the choice of the Hilbert space" (their p. 21).
  They note that agreement with the Euclidean result of Whiting and York becomes exact with a suitable weight.

They also remark (p. 15) that the stable saddle is the one whose box lies inside the closed photon orbit: further
prior art for the coincidence discussed in `PROOF.md`.

## 2. What a contour can carry at one loop

**Lemma.** Let Q be a non-degenerate complex symmetric form on ℂⁿ, and Γ a real n-plane with Γ ⊕ iΓ = ℂⁿ on which
Re Q is positive definite. Then ∫_Γ exp(−Q) dⁿz = ± π^(n/2) (det Q)^(−1/2).

*Proof.* In a real basis B of Γ the integral is π^(n/2) det B / √det(BᵀQB), with the principal root, and
det(BᵀQB) = (det B)² det Q. ∎

So every convergent contour of this kind gives the same number up to a sign. A prescription therefore carries
exactly two pieces of information at one loop:

1. **for which saddles it converges**, and
2. a sign convention.

This is why "rotate everything negative" (Gibbons–Hawking–Perry applied to all modes) is wrong for unstable
saddles even though it gives the right magnitude: it converges where it should not.

## 3. The comparison

- **Convergence.** The LMS contour converges iff every eigenvalue has positive real part. By `PROOF.md` and
  `ADS2.md` that holds exactly when the wall has not passed a zero-mode radius, which by `DET.md` §1 is exactly
  I″ > 0. The reduced integral has a Gaussian peak under the same condition. **The two prescriptions accept and
  reject the same saddles.**
- **Value.** Where both converge, `DET.md` gives det L / det G ∝ −3 f(R) I″/((1+λ)R). The rotated integral's
  one-loop factor is therefore (I″)^(−1/2) times a local factor. The reduced integral's is (2π/I″_m)^(1/2) times
  its measure. They agree up to a local factor, and by §1 the reduced theory does not fix that factor either.
- **Independence of α.** All α-dependence on the rotated side is in the local factor. The reduced side has no α.

So, at one loop in this sector: **any totally real contour that converges exactly on the thermodynamically stable
saddles reproduces the reduced Hamiltonian theory, and the LMS contour is such a contour for every α in the
window.** The rule is one representative of the class that the Hamiltonian theory selects. The specific rotation
is not derived, and by the lemma it could not be: it is not observable.

## 4. Why this is the mechanism and not a coincidence

`DET.md` shows where the conformal modes go. Rotated, they form a tower with positive eigenvalues whose
determinant equals the ghost determinant up to local factors. In the Hamiltonian reduction the same degrees of
freedom are removed by solving the constraints. The rotation is the covariant counterpart of that elimination: it
is what lets the conformal tower cancel against the gauge volume instead of diverging.

## 5. What is not derived

1. **The covariant contour from the canonical one, constructively.** The route "integrate the lapse along the
   imaginary axis to impose the constraint" does not land on the reduced theory in this sector without care at the
   bolt: the 11 Nov study found the static constraint surface has two extra directions there (area and cone
   angle), one of them negative. Louko and Whiting handle this with the bifurcation-sphere term. I did not connect
   the two.
2. **Beyond one loop.** The lemma is Gaussian. Horowitz, Marolf and Santos argue that non-linearly the action is
   unbounded even on the constraint surface.
3. **Other sectors.** The reduced theory exists only for spherical symmetry. Time-dependent spherical modes are
   removed by its constraints; on the covariant side they should cancel against ghosts as the static conformal
   tower does. Not checked.
4. **Λ > 0.** The rule's convergence domain there is not the thermodynamic one (15 Oct notes), so by §2 it is not
   in the right class. Whether a reduced Hamiltonian answer exists to compare with was not examined.
5. **The rotated side's inputs.** `ADS2.md` and `DET.md` are unrefereed. The local Gel'fand–Yaglom factors were
   not computed.
