# Can the conformal-mode rotation be derived? A scoping of route 4

*11 November 2026. Scoping: a record check, a literature read, one proof sketch and two numerical probes. Not
refereed. Nothing outside this folder was changed, and nothing was committed.*

## Files

| file | contents |
|---|---|
| `index_slices.py`, `index_slices_log.txt` | three indices in the static spherical sector (d = 4; 11 saddles; N = 24, 36, 48): the LMS index, the index on the Hamiltonian-constraint surface, the index on the constant-scalar-curvature slice |
| `york_direction.py`, `york_direction_log.txt` | the Hessian on the discrete constraint surface against an L² Gram matrix (9 saddles; N = 24 … 64) |
| `REPORT.txt` | summary, at most 60 lines |

Both scripts import the 15 Oct engine unchanged.

Tags: **[P]** proved here (sketch level unless stated), **[L]** from the literature, **[N]** numerical,
**[C]** conjecture or reading.

## Verdict

**No derivation is available, and none of the first-principles routes can give more than the index.**

1. The statement "the constrained one-loop integral has phase (−i)^m, with m the Morse index on the constraint
   surface" is the standard *procedure*, not a theorem. Horowitz, Marolf and Santos say in 2025 that they do not
   know how it could be derived. **[L]**
2. Lorentzian derivations (Marolf 2022, Chen 2025) reach one finite-dimensional integral over the horizon area.
   They say which saddles contribute. They do not give a contour for the fluctuations. **[L]**
3. No first-principles route contains the DeWitt parameter α, so none can select it or justify the mode-by-mode
   rotation. What a derivation could fix is the index, and the index is α-independent already. **[P]/[L]**
4. One thing here may be new and is small: at quadratic order about any static saddle the Hessian is linear in the
   lapse for *all* perturbations, which ties the LMS index to the constraint-surface index up to one
   boundary-localised unit. Numerically that unit is the same in all nine saddles tested, de Sitter caps included.
   **[P] sketch, [N]**

For the paper: route 4 does not supply a derivation. It supplies one proposition linking the LMS rule to the
constraint-surface procedure, and a clear statement of what is and is not derivable.

## 1. What the record already closed

- **Covariant contours (15 Oct, refereed).** On flat space, wave by wave, the LMS plane is transported along the
  signature path and its physical factor converges at every angle. For timelike k the Lorentzian end rotates only
  the gauge-invariant conformal mode: the covariant (Mazur–Mottola) form of the Gibbons–Hawking–Perry rotation. The
  transported rule converges iff λ is in the window, and the rotated plane is the same for every λ in the window.
  *Closed:* the flat-space, per-wave question. *Not done there:* curved saddles, horizons, walls, and any
  derivation from Tr e^{−βH} (its §7).
- **Carlip–Teitelboim (15 Oct, representative note §7).** The period and the opening angle are boundary values of
  the lapse, a multiplier with no norm. The canonical form has no analogue of α. It fixes an order of operations
  (exact transforms last), not a norm.
- **Statement A (11 Nov, sketch).** Δ_I is α-independent and equals the Morse index on the linearised
  constant-scalar-curvature slice; in the static spherical sector it equals [C < 0] for black holes.

So before this note the record already said: α has no canonical meaning, and only the index can be physical.

## 2. What the literature says

- **Horowitz–Marolf–Santos, arXiv:2505.13600** (HTML read, first 100 of 106 thousand characters).
  - The practice, after Garriga et al., Gratton–Turok and Kol: linearise in a natural foliation, rotate the
    multipliers to do the constraint integrals, and call the saddle stable iff the remaining quadratic action is
    positive. That action is the covariant action on the constraint surface. **[L]**
  - Nonlinearly the action is unbounded below on the constraint surface (closed, asymptotically flat and
    asymptotically AdS slices), and also at fixed scalar curvature with a rotated conformal factor. The examples
    are large configurations, not quadratic fluctuations. **[L]**
  - Footnote 3: no sharp contradiction with the quadratic procedure is known, but they do not see how it could be
    derived. **[L]**
  - Appendix A: for a static background whose slices are Einstein with non-positive curvature, the quadratic
    action is non-negative on the linearised Hamiltonian-constraint surface. No bolt or wall is treated;
    Schwarzschild slices are not Einstein, so the black hole is not covered. **[L]**
  - Footnote 1: in the canonical form with independent momenta, imposing the constraints does not bound the action
    even at linear order; the momenta must be integrated out first. **[L]**
- **Marolf, arXiv:2203.07421** (ar5iv read in full). Z(β) = ∫dT f_β(T) Z_L(T) over real Lorentzian metrics with
  codimension-two defects. After T, the area integral ∫dA e^{A/4G − βE} remains. Saddles with positive specific heat
  are local minima of the free energy and contribute. Nothing is said about fluctuation contours; deriving
  Euclidean contour prescriptions from the Lorentzian integral is listed as open. **[L]**
- **Chen, arXiv:2501.08409** (HTML, first third read). The same with area, angular momentum and charge. Stability
  is a statement about a three-variable integral, not about the fluctuation operator. No one-loop determinant, no
  conformal mode, no phase for unstable saddles. **[L]**
- **Liu–Marolf–Santos, arXiv:2310.08555** (abstract re-read; full text read on 16 Oct). The rule is a rule of
  thumb; the metric choice is called ad hoc; the support is agreement with thermodynamics. **[L]**
- **Dasgupta–Loll, hep-th/0103186** (abstract only). A non-perturbative Wick rotation in proper-time gauge; the
  conformal divergence is cancelled by the Faddeev–Popov determinant, under assumptions. **[L]**

**Not read** (not on arXiv, or not reached): Schleich PRD 36 (1987) 2342; Hartle–Schleich; Mazur–Mottola NPB 341
(1990) 187; Whiting–York PRL 61 (1988) 1336; Garriga–Montes–Tanaka; Gratton–Turok; Kol hep-th/0608001;
Marolf–Santos 2202.11786, where the rule of thumb first appears. Statements about these are second-hand, through
HMS, the gauge-metric paper and the 15 Oct notes. The last one matters most: it may already compare the rule with
the constraint-surface procedure.

## 3. Item 1: the phase and the two slices

**The claim as posed is not a theorem.** Its first half is the procedure of §2, underived. Its second half,
m = Δ_I, is the part that can be examined.

**Lapse-linearity for all perturbations [P, sketch].** In ADM form the Euclidean action is ∫N[K-terms/N² − (³R −
2Λ)]√h plus boundary terms. About a static saddle the background extrinsic curvature and shift vanish and the
background constraint holds. At second order, every term containing δN twice is multiplied by a background
quantity that vanishes. So Q = 2⟨δN, D(δh)⟩ + Q′(δh, δshift), with D the linearised Hamiltonian constraint. The
15 Oct notes checked this in the static sector only (to 40 digits); here the lapse-only block is zero to 10⁻¹⁸ in
every case **[N]**. The non-static case was not checked numerically.

**Consequence [P, formal].** For a form that vanishes on a subspace A and pairs it with full rank, the inertia is
(dim A, dim A) plus the inertia on A^⊥/A. With A the lapse perturbations, A^⊥ is the constraint surface. The
DeWitt norm has one negative direction per point, the trace. So

> Δ_I = m_H + (number of lapse directions − number of trace directions),

and the bracket is a difference of two infinite numbers. It is where the bolt and the wall enter.

**Numerics [N]** (static spherical sector, areal gauge c = c_h ψ, so no gauge direction is left):

- Lapse directions vanishing at both ends: N − 1. Trace directions: N. The rank is full in every case.
- The discrete constraint surface is 3-dimensional. One direction is null in the continuum: its eigenvalue falls
  like N⁻² and its sign varies. The other two converge.
- Inertia of the two convergent directions, and the engine's Δ_I at α = −1:

| saddle | York [C < 0] | convergent directions (−, +) | Δ_I (engine) |
|---|---|---|---|
| flat black hole, R/r_h = 1.2 | 0 | (1, 1) | 0 |
| flat black hole, R/r_h = 3 | 1 | (2, 0) | 1 |
| AdS black hole, r_h = 1, R = 4 | 0 | (1, 1) | 0 |
| AdS black hole, r_h = 0.3, R = 3 | 1 | (2, 0) | 1 |
| de Sitter black hole, r_b = 0.3, R = 0.6 | 1 | (2, 0) | 1 |
| de Sitter black hole, r_b = 0.3, R = 0.78 | 0 | (1, 1) | 0 |
| de Sitter cap, R = 0.9 | 1 | (1, 1) | 0 |
| de Sitter cap, R = 0.5 | 1 | (1, 1) | 0 |
| de Sitter cap, R = 0.2 | 1 | (1, 1) | 0 |

- **Δ_I = n₋(convergent directions) − 1 in 9 of 9.** The −1 is the bracket above: N − 1 against N.
- York's one-parameter reduced action agrees with n₋ − 1 for the six black holes and not for the three caps.

**Reading [C].** The constraint surface in this sector has two directions, not one. One is York's smooth family.
The other is not identified here; the count of functions suggests the mass perturbation with the horizon held at
its coordinate position, which is not smooth at the bolt. For black holes it is negative and the York direction
carries the sign of the heat capacity. For caps the form has inertia (1, 1), so York's direction can be negative
while the count after the universal −1 is zero. The York tangent was not constructed, so this is not verified.

**The constant-scalar-curvature slice [P, exact].** Δ_I = m_R − n₊(Q on the conformal directions). For Λ ≤ 0 the
last term is zero and m_R = Δ_I. For Λ > 0 it is 1 on the caps with R = 0.5, 0.2 and on the de Sitter black hole
at R = 0.78, and 0 on the cap with R = 0.9 **[N]**. So the two slices give different indices for Λ > 0:

| saddle | m_H (York) | m_R | Δ_I |
|---|---|---|---|
| black holes, Λ ≤ 0 | [C < 0] | [C < 0] | [C < 0] |
| de Sitter black hole, R = 0.78 | 0 | 1 | 0 |
| de Sitter cap, R = 0.9 | 1 | 0 | 0 |
| de Sitter cap, R = 0.5, 0.2 | 1 | 1 | 0 |

A direct count of m_R through n₋(Q) in the areal gauge is off by one for the AdS cases, because the null direction
has the wrong sign there; the table uses the identity with the engine's Δ_I instead.

## 4. Item 2: is α, or the mode-by-mode rotation, derivable?

**No. [P]/[L]**

- The canonical form has no norm on multipliers and no α (Carlip–Teitelboim; 15 Oct).
- The Lorentzian derivations end in a finite-dimensional integral and never meet the fluctuation operator.
- The index is α-independent (statement A), and the excess is zero inside the window for Λ ≤ 0 on the evidence so
  far. So inside the window every α gives the same count, and no principle that fixes the count can tell them
  apart.
- On flat space, where a derivation exists (Schleich; Hartle–Schleich; not read here), the rotated plane is the
  same for every α in the window (15 Oct, covariant contours). The rotation of eigenvectors of L is one
  representative of a class of contours giving the same Gaussian.
- The DeWitt parameter does appear canonically in one place: the supermetric, fixed to the general-relativistic
  value by the action. Through the published Proposition 8.1 that is λ = −1/2. It is a statement about the
  Hamiltonian, not about a contour, and the count does not depend on it.

## 5. Item 3: where it fails

- **De Sitter caps.** York's index is 1; Δ_I is 0. By §3 the conflict is between York's one-parameter reduction and
  the two-direction constraint surface, not between the constraint surface and the LMS index. Unresolved. The 15
  Oct reading (the reduced action rotates the cap's volume mode, procedure II of Ivo–Maldacena–Sun) is neither
  confirmed nor refuted by this.
- **HMS's examples.** They are large configurations. They do not contradict any quadratic statement, and their
  own Appendix A is a quadratic positivity result. What they remove is the hope of deriving the quadratic
  procedure from a convergent nonlinear integral over the constraint surface. Any derivation has to start from the
  Lorentzian integral.
- **Their footnote 1.** "Reduced phase space with the lapse on an imaginary contour" is not enough as stated: with
  independent momenta the constrained Euclidean action is unbounded already at linear order. The momenta have to
  be integrated first, which returns the covariant action on the constraint surface.

## 6. Item 4: what would be new

- **Possibly new, small:** lapse-linearity of the Hessian for every perturbation of a static saddle, and with it
  "Δ_I equals the constraint-surface index up to one boundary unit", for every α. It links the LMS family to the
  Garriga–Gratton–Turok–Kol procedure. Before any claim: read Marolf–Santos 2202.11786 and Kol, and settle the
  boundary unit analytically.
- **Not new:** everything in §2; the flat-space rotation; that the Lorentzian route gives the specific-heat
  criterion.
- **Not available:** a derivation of the rotation on a curved saddle.

## 7. Caveats

- d = 4, static spherical sector, three resolutions; α = −1 for the engine's Δ_I.
- The integer counts on the discrete constraint surface rest on separating one continuum-null direction by its
  N⁻² scaling. Two of the "convergent" eigenvalues converge slowly (flat R/r_h = 3; AdS r_h = 0.3).
- The second constraint-surface direction and the York tangent were not identified.
- Lapse-linearity beyond the static sector is a sketch.
- Several primary sources were not read (§2).
