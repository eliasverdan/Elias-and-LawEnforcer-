# The wall problem: one scalar equation, and an α-independent criterion

*11 November 2026, later the same day as `NOTE.md`. Derivations are sketches; the numerics are d = 4 unless stated.
Not refereed. Nothing outside this folder was changed, and nothing was committed.*

> **Update, later on 11 Nov.** The positivity statement is proved for walls inside r\* = 3m/2, which in flat space
> is exactly the thermodynamically stable range: see `PROOF.md`. §5 item 1 below ("I did not find the identity") is
> superseded; the identity is in the variables (b, c), not (A, ζ). AdS cavities with R > r\* stay open.

## Verdict

**The converse with a wall (statement C of `NOTE.md`) is not proved, but it is reduced.** In the static spherical
sector the whole spectrum of the LMS operator in a cavity, for every α, is the root set of one scalar equation. For
Λ ≤ 0 and α in the window, that equation gives a sufficient condition for stability that contains no α:

> **Re W(μ) > 0 for every μ with Re μ ≤ 0**, where W is a function of the transverse-traceless (TT) radial
> equation of the background alone.

Numerically W satisfies this in every thermodynamically stable cavity tried (15 geometries, §4). In unstable
cavities it fails only in a narrow lobe on the negative axis, which the grid barely resolves. What is missing is a
proof of that one positivity statement.

| piece | status |
|---|---|
| Every eigenmode is a conformal slice mode plus a TT solution; the secular equation (§1) | derived; confirmed against the engine to 4·10⁻⁴ on 74 eigenvalues, complex pairs included |
| The scalar side maps the closed left half-plane into the first quadrant, for α in the window and Λ ≤ 0 (§2) | proved (Neumann expansion); checked at 864 points; fails outside the window as it should |
| Hence: Re W > 0 on the closed left half-plane implies LMS stability at every α in the window (§3) | follows from the two lines above |
| Re W > 0 on the left half-plane (§4) | **numerical only**; this is the open step |
| The lower bound of `NOTE.md` §4 and "no excess" | numerical: 1,152 cases in d = 4 and 5, 22,975 negative-norm modes, no violation |

## 1. The secular equation

Let φ be the solution of −∇²φ = Lφ that is regular at the bolt. The tensor

> h_c[φ] = [(1+λ)L − κ] φ g + (1+nλ) ∇∇φ

lies on the slice, has trace [(n−1)L − nκ]φ, and solves the eigen-equation in the bulk with
μ = (n−2)[κ − (1+λ)L]/(1+nλ). This is the trace lemma in explicit form; the eigen-equation is local, so it holds
for any local solution φ.

In a cavity an eigenmode with eigenvalue μ is h = h_c[φ] + h_TT, where

- L = L(μ) = [κ + μσ]/(1+λ), with σ = −(1+nλ)/(n−2), which is positive in the window;
- h_TT is the regular TT solution of (Δ_L − 2κ)h = μh. It does not depend on λ.

Write h = diag(a, b, c, …, c) in mixed components. The Hessian of φ has components (f′/2)φ′ and (f/R)φ′ along the
wall. The two Dirichlet conditions a = c = 0 at the wall then give

> μ (1 − Θ(μ)) = (n−2) Φ(L(μ)) [ f′(R)/2 − Θ(μ) f(R)/R ],

with Θ(μ) = a_TT/c_TT at the wall and Φ(L) = φ′/φ at the wall. All dependence on α is in L(μ).

An equivalent form separates the two sides. The wall data of any static spherical tensor can be written as
A γ_ij + 2ζ K̃_ij, a dilation of the wall metric plus a normal displacement of the wall (K̃ is the extrinsic
curvature; this needs K̃ not proportional to γ, see below). Put

> W(μ) = −2ζ/A for the TT solution = (c − a)/((f′/2)c − (f/R)a),   x_λ(μ) = (n−2)Φ(L(μ))/(−μ).

Then **μ is an eigenvalue iff −W(μ) = x_λ(μ)**.

*Checks (`secular.py V`).* The TT system was derived symbolically from the Lichnerowicz operator and integrated
from the bolt. At 74 engine eigenvalues (flat and AdS cavities, α = −0.7 … −1.6) the two sides agree to a relative
4·10⁻⁴ at worst, limited by the crude start at the bolt. The complex pairs of `NOTE.md` §4 satisfy it too.

*Thermodynamics in the equation.* Put τ∞ = R f′(R)/(2 f(R)), the ratio of the two wall components of ∇∇φ. In
four-dimensional flat space τ∞ = 1 exactly at York's radius R = 3r_h/2. There K̃ is proportional to γ, the
decomposition above degenerates, and the equation loses its α-dependence. In AdS the zero-mode condition is
Θ(0) = τ∞.

## 2. The scalar side

The Neumann eigenfunctions ψ_k of −∇² in the cavity (eigenvalues ν_k ≥ 0, ν₀ = 0) give

> 1/Φ(L) = (wall factor) × Σ_k ψ_k(R)² / (ν_k − L),

so 1/x_λ is a positive combination of terms u/(A_k + Bu) with u = −μ, A_k = ν_k + |κ|/(1+λ) ≥ 0 and
B = σ/(1+λ). In the window with Λ ≤ 0, B > 0. Each term maps the closed fourth quadrant of u into itself.
Therefore:

- for real μ < 0, x_λ(μ) is real, positive and increasing;
- for Re μ ≤ 0 < Im μ, x_λ(μ) lies in the closed first quadrant.

Outside the window B or σ changes sign and this fails. That is where the window enters.

*Check (`probe_halfdisc.py`).* 864 points of the second quadrant, six geometries, four values of α in the window:
all inside the predicted region. For α = −0.3 and −2.3, 369 of 432 points fall outside it.

## 3. The criterion

An eigenvalue with Re μ ≤ 0 needs −W(μ) = x_λ(μ), and Re x_λ ≥ 0 there. So

> if Re W(μ) > 0 for all μ with Re μ ≤ 0, the saddle is LMS-stable for every α in the window.

The condition is a statement about the TT equation of the background and nothing else. It explains LMS's central
observation, that the verdict of the rule does not depend on α inside the window: every α is tested against the
same function.

In terms of Θ, the condition says that Θ(μ) stays outside the closed disc with diameter [1, τ∞].

## 4. What the numerics say about W

`probe_X.py` (ten geometries, 196 points in each of the first and second quadrants): Re W > 0 at every sampled
point of both quadrants. W itself is not of fixed Nevanlinna type: the sign of Im W in the upper half-plane changes
between geometries.

`probe_W.py` (dense: 22 geometries, 930 points of the closed second quadrant each, down to Im μ = 10⁻⁴, and 200
points of the negative real axis):

- Re W > 0 at all 20,460 points of the second quadrant.
- In the 15 thermodynamically stable geometries, W > 0 at all 200 points of the negative axis, with its minimum at
  μ = 0⁻.
- In the 7 unstable ones, W ≤ 0 was caught at 0 or 1 of the 200 points. The engine finds a negative eigenvalue in
  such cavities, so W must reach −x_λ < 0 there: the negative interval is a narrow lobe next to a pole, and the grid
  mostly steps over it. Close to that pole Re W must also turn negative off the axis, so in unstable cavities the
  sampled positivity in the second quadrant cannot be exact. This was not resolved.

Re W > 0 cannot hold on the whole plane off the real axis: a non-constant meromorphic function cannot have positive
real part on both half-planes. The complex pairs with Re μ > 0 sit near real poles of W on the positive axis, where
Re W changes sign.

## 5. What a proof needs

1. Re W(μ) > 0 for Re μ ≤ 0, Im μ ≠ 0. A natural route is a Green identity for the TT equation with the boundary
   form written in the variables (A, ζ). I did not find the identity. The TT form is indefinite on Schwarzschild,
   which is the obstacle.
2. W(μ) > 0 on the negative real axis iff C > 0. This should follow from oscillation theory and the explicit μ = 0
   solution (the mass perturbation in TT gauge).
3. For C < 0: exactly one negative root, with positive norm. The index theorem of `NOTE.md` already gives at least
   one.
4. The same reduction in d dimensions and for non-spherical sectors, where the wall carries more data.

I put the odds of items 1 and 2 at moderate. They are now questions about one explicit ordinary differential
equation, which is a much smaller problem than the one `NOTE.md` §4 left.

## 6. Status

**New here:** the explicit conformal slice mode h_c; the secular equation; the dilation/displacement reading of the
wall data and the role of τ∞; the first-quadrant property of the scalar side as the origin of the window; the
α-independent criterion.

**Caveats:** n = 4 in `secular.py`; static spherical sector only; the derivation of §1 assumes the eigenmode's TT
remainder is the regular TT solution, which the residual check supports but does not prove; completeness of the
root set against the engine spectrum was checked on the lowest six modes per case only.
