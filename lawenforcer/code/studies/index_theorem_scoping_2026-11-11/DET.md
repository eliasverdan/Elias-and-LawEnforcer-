# The one-loop determinant of the static spherical sector

*12 November 2026, a side session forked from the main one. Not refereed. Four dimensions, static spherical
sector, AdS (s > 0); the flat limit is not coded. Nothing outside this folder was changed, and nothing was
committed.*

> **Referee, 12 Nov** (`referee/REFEREE_DET_DERIVATION_2026-11-12.txt`; dispositions in
> `referee/DISPOSITIONS_DET_DERIVATION_2026-11-12.txt`). Everything stated below as exact was re-derived and is
> exact, in flat space too. **The headline is not established as written:** the value of a characteristic function
> at 0 is fixed by a normalisation, not by its zeros, so "det L/det G ∝ S̃(0)/C_g(0)" has no content without the
> large-|μ| constants. The referee computed them (leading WKB, checked to about 0.3 %, on the negative axis only)
> and finds det L/det G = c(λ) · I″_York · f(R)^(3/4) / √(r_h(1+3s r_h²)/2): the non-local factor does cancel and
> I″ is what remains, with endpoint factors that are **not** independent of R and r_h. That corrected statement
> does not depend on the LMS rotation. Also: "the conformal tower is the ghost tower, mode family by mode family"
> is not supported (the two towers have different densities); the τ–r block's ghost Jacobian is not accounted for;
> the displayed ratio is negative on stable saddles (a normalisation artefact); and the reference to "`ADS2.md` §6
> item 1" is stale (it is now §5 there, proved). The text below is the side session's, unchanged.

## Result

In this sector the fluctuation determinant of the LMS-rotated integral, divided by the Faddeev–Popov determinant,
is the second derivative of York's reduced action, times an explicit local factor, for every α in the window:

> det L / det G  ∝  S̃(0)/C_g(0)  =  −3 f(R) I″_York(r_h) / ((1+λ) R).

The left-hand "∝" is the Gel'fand–Yaglom relation between a determinant and its characteristic function; the
right-hand equality is exact.

Three facts make this up.

1. **The physical factor is York's.** The regular TT solution at μ = 0 is known in closed form (a mass variation
   plus a rescaling of τ plus a radial diffeomorphism). Its wall combination is
   **D_TT := f b + q c = −2 f(R) · ∂²I_York/∂r_h²**, exactly.
2. **The conformal tower is the ghost tower.** At μ = 0 the secular function factorises as
   S(0) = φ′(R) · D_TT / R, where φ solves the scalar equation with L₀ = κ/(1+λ). The gauge operator on radial
   vector fields has eigenvalues 4[(1+λ)L − κ] on the Neumann spectrum of the same scalar operator, so its
   characteristic function at zero is φ′(R)/L₀ with the same φ. **The non-local, α-dependent factor φ′(R) is common
   and cancels.**
3. **The characteristic functions are the right ones.** S̃(μ) = S(μ)/(μ − 2s) has exactly the LMS eigenvalues as
   zeros, and C_g exactly the gauge eigenvalues.

So the one-loop contribution of this sector is (I″_York)^(−1/2) times local factors. That is the Gaussian
evaluation of ∫ dr_h exp(−I_York(r_h)), York's reduced integral, which Louko and Whiting (gr-qc/9411017) obtained
from the reduced Hamiltonian theory by tracing the continued evolution operator.

| piece | status |
|---|---|
| Closed-form μ = 0 TT solution; D_TT = −2 f(R) I″_York | exact (computer algebra, `zero_mode_closed.py`); numerical cross-check 5·10⁻⁶ |
| Gauge eigenvalues = 4[(1+λ)L − κ] on the Neumann spectrum | checked against the engine, 6.8·10⁻⁸ |
| Zeros of S̃ are the LMS eigenvalues; zeros of C_g the gauge eigenvalues | second traces agree to 3·10⁻⁴ and 4·10⁻⁴ in 20 cases, stable and unstable, complex pairs included |
| Cancellation of the scalar factor | exact, given the two lines above |
| The local Gel'fand–Yaglom normalisation (how det relates to the characteristic function as α and the geometry vary) | **not computed** |
| Louko–Whiting's result | read at abstract level only |

## 1. The zero-eigenvalue solution

With δf = −δm/r and ξ = −εr/6 + C/r²,

> a = δf/f + ε + ξf′/f,   b = −δf/f + 2ξ′ − ξf′/f,   c = 2ξ/r

is traceless, and solves the TT system at μ = 0 iff 2δm = εm + 12Cs. Regularity at the bolt fixes C, and
b(r_h) = 1 fixes the scale. Then a = b and b + c = 0 at the bolt, and

> f b + q c at the wall = −[6R³r_h²s² − 2R³s + 6R r_h²s − 2R + 3r_h⁵s² + 2r_h³s + 3r_h] / (2R(3r_h²s + 1)),

which is −2f(R) times York's I″(r_h) at the regular period. It vanishes exactly at the thermodynamic transition.
This also supplies the proof, missing in `ADS2.md` §6 item 1, that the zero-mode radius is the thermodynamic
transition radius.

## 2. The two characteristic functions

With b(r_h) = φ(r_h) = 1 and L = L(μ):

> S(μ) = −(μ/2)(b + 3c) φ(R) + φ′(R)(f b + q c)/R.

This is the determinant of the two wall conditions, entire in μ. It has one spurious zero at μ = 2s, where the
conformal mode is itself traceless, so S̃ = S/(μ − 2s).

For the gauge operator, ξ = ∇ψ gives P†P ξ = ∇[4((1+λ)(−∇²) − κ)ψ], with ξ^r = 0 at the wall, a Neumann condition
on ψ. So C_g(g) = φ′_L(R)/L with L = (g/4 + κ)/(1+λ); the division removes ψ = const.

At zero both are evaluated at the same L₀ = κ/(1+λ).

*Checks (`det_checks.py`, `det_checks2.py`).* For a characteristic function of order one half,
Σ 1/μ_i² = −(log S̃)″(0). Against the 15 Oct engine at N = 56: 20 cases (five AdS cavities, four values of α),
worst relative difference 2.6·10⁻⁴ for the LMS spectrum and 4.4·10⁻⁴ for the ghosts, limited by the truncated
spectra. The first traces agree to about 1 %, with the engine sum always slightly low, as a missing positive tail
gives. (`det_checks.py` reports that first-trace check as a failure because its tail tolerance was set too tight;
the second-trace test supersedes it.)

## 3. What this says about the rotation

- The rotated conformal modes do not disappear: they form a tower with positive eigenvalues. But their determinant
  equals the Faddeev–Popov determinant up to local factors, mode family by mode family. This is the Mazur–Mottola
  mechanism (the gauge Jacobian cures the conformal factor), here exact on a black-hole background in one sector.
- What is left is the determinant on the physical direction, and it is York's. All α-dependence is in local
  factors.
- So in this sector the rotation is the prescription under which the covariant one-loop integral reproduces the
  reduced phase-space one. With the unrotated contour the conformal tower would contribute a divergent factor
  instead of cancelling.

This is a consistency result, not a derivation: it shows the rotated integral gives the first-principles answer,
not that first principles force the rotation.

## 4. What is not done

1. The local normalisation factors. Their α-dependence should be absorbable in the measure; this was not shown.
2. The flat-space limit (s = 0), where the spurious zero and the ghost's constant mode both sit at zero.
3. The τ-dependent spherical modes, which the reduced theory removes by constraints. They should cancel against
   ghosts in the same way; not checked.
4. Reading Louko–Whiting in full and matching their measure.
5. Other sectors and dimensions. Refereeing.
