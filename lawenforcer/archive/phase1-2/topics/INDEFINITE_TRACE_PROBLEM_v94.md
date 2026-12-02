# The indefinite spectral trace on SL(4,R)/SO(3,1): a sharply-posed open problem

**Status:** standalone, math-facing problem statement extracted from the
metric-bundle Standard-Model programme (monolith v94, `rem:noncompact-definability`,
`rem:dang-wrochna-import`; scripts 156, 159, 179, 187, 234, 235).
**Date:** 2026-07-14.
**Purpose:** turn the programme's certified wall into a citable invitation. Everything
below is stated so that a spectral-theory or microlocal-analysis reader needs no
knowledge of the physics programme.

---

## 1. The object

Let `Q = SL(4,R)/SO(3,1)` be the 9-dimensional semisimple pseudo-Riemannian symmetric
space (the "non-compact fibre coset"), with invariant metric induced by the Killing
form — signature `(6,3)` on the tangent space at the base point, restricted root
system A₃ with all root multiplicities 1, and Harish-Chandra Plancherel density

    |c(λ)|⁻² ~ Π_{i<j} |λ_i − λ_j|  ~  |λ|⁶   (|λ| → ∞),

so that spectral sums over the principal series grow like ∫ |λ|⁶ d³λ ~ Λ⁹⁻¹⁰ under a
cutoff Λ (one more power from the radial direction of the full cone
`GL(4,R)/O(3,1) = R⁺ × Q`).

Let `D` be an invariant Dirac-type (first-order, formally self-adjoint) operator on a
homogeneous Clifford bundle over `Q`, self-adjoint with respect to an invariant
**Krein** (indefinite) inner product ⟨·,J·⟩ — not with respect to any Hilbert inner
product. The physics-side operator is the fibre Dirac operator of a bundle of
Lorentzian metrics; its essential features are: (i) the J-negative index is
**infinite** and grows like Λ¹⁰ under a spectral cutoff, and (ii) invariant
perturbations of interest are **fibre-constant and non-decaying** (they do not vanish
at infinity in `Q`).

## 2. The problems

**Problem 1 (definability).** Construct a first-principles regularized trace

    Tr_reg f(D²/Λ²)     (f Schwartz-class, or f(x) = x⁻ˢ meromorphically in s)

on `Q`, canonical in the sense of depending only on (Q, invariant structure, J), with
a well-defined asymptotic expansion in Λ (equivalently: meromorphic continuation in s
with computable residues). The known Riemannian technology (heat kernel/zeta) fails —
D² is not bounded below and not elliptic-with-definite-symbol; the known Krein
technology (definitizable operators, Langer's theorem) fails — definitizability is
automatic only for **finite** negative index (Pontryagin Π_k), and here the index is
genuinely Π_∞.

**Problem 2 (stability / choice of prescription).** If a definition exists (e.g. via
Feynman-type complex powers), determine whether the result is prescription-independent,
and compute the analogue of the Wodzicki/Guillemin residues on `Q`. The
Dang–Wrochna line [DW1, DW2] defines Lorentzian zeta-function **densities** for wave
(and, in current work, Dirac-type) operators on asymptotically Minkowski spacetimes via
Feynman propagators, with the scalar curvature appearing as a residue. The transfer
problem is genuine: their setting is a globally hyperbolic **spacetime** with scattering
structure at infinity; `Q` is a semisimple symmetric space of rank 3 whose "infinity" is
a Furstenberg-type boundary, and whose principal-series growth |λ|⁶ has no
asymptotically-flat analogue.

**Problem 3 (the supertrace datum).** For the graded (Bose–Fermi) extension relevant
to the physics, compute the regularized supertrace

    Str_reg M²  =  "Σ_bosons m² − Σ_fermions m²"   on Q.

The programme's internal computation (graded heat-density subtraction per unit fibre
volume; scripts 156/159/179, interpretation corrected by script 234) gives the
coefficient `Str M² = −(27/4) R_X` (R_X the base scalar curvature) and proves it
stable against every grading/involution the structure owns.  This is not ordinary
trace-class membership: script 234 proves that a nonzero fibre-constant multiplier
is noncompact independently of signed moment cancellation.  A first-principles
regularized density should reproduce this coefficient or expose the obstruction.

**Problem 4 (nonlinear local closure).**  A trace-compatible crossed product of
the four physical spinor channels can be formed from normalized Weyl
intertwiners.  Its finite character algebra is closed, but the programme's
geometrically local fields have diagonal spectral support rather than Weyl-graph
support.  Script 235 proves that generic gauge and matter currents drive the
five-term Euler--Lagrange equations out of the crossed product.  The open
mathematical problem is therefore not merely to construct a trace on the vacuum
algebra, but a covariant weight/averaging and relative functional calculus that
also accommodates these local channel-mixing kernels.  Script 236 constructs
the canonical weight from the four densities.  Its modular flow is singular at
imaginary time on homogeneous local transitions (`rho_a/rho_b ~ |u|^-2` at
Weyl walls), and the ordinary gauge variation is `Tr([h,K]X)`, generically
nonzero.  Thus the remaining problem is specifically to construct a twisted
modular gauge/BRST theory and its anomaly descent, or prove that none can retain
the required locality and five-term field content.

## 3. What is already certified (so the reader does not re-derive it)

1. **Factorization.** `GL(4,R)/O(3,1) = R⁺ × Q`. On the R⁺ (conformal/trace) factor
   the negative directions form a **discrete tower** after compactification — one per
   conformal Fourier mode.  *(Correction 2026-07-13: an earlier version of this note
   called the compactified problem "Pontryagin Π₁"; that conflated the pointwise
   bundle rank (one) with the global Hilbert index, which is countably infinite.
   The compactified conformal sector is handled not by finite-index/Langer theory
   but by the mode-wise Gibbons–Hawking–Perry rotation of the full conformal tower,
   whose rotated trace converges; the programme's internal tools act there.  See the
   companion note `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md`.)*  Either way, this
   factor is under control, and the difficulty lives entirely on `Q`, where the
   negative directions carry the **continuous** `|λ|⁶`-density spectrum and no
   mode-wise rotation with uniform phase exists. [scripts 187 (Q1), 203, 204]
2. **No polarization shortcut.** The relevant fibre metric has signature (6,4):
   maximal isotropic dimension 4 ≠ 5, so no real polarization/para-complex structure
   exists; split-signature methods are a category error here. [script 187]
3. **No dynamical-involution shortcut.** The natural candidate involution (the "Shiab"
   pairing) squares to −1 in Lorentzian signature; it defines a dynamical equation,
   not a spectral fundamental symmetry. [script 187]
4. **Perturbation pathology is structural.** The physically-forced perturbations are
   fibre-constant and non-decaying, so the J-negative defect proliferates across the
   |λ|⁶ continuum: no relatively-compact-perturbation argument can reduce Π_∞ to Π_k.
   [prop:coupled-nogo; script 187]
5. **The payoff is capped, honestly.** Even a complete solution of Problems 1–2
   reproduces the unsuppressed `Str M² = −(27/4) R_X` (Problem 3's internal answer):
   in the physics programme this means the construction closes a **foundations** gap
   (the rigour class of an entire analytic layer), not the cosmological-constant
   magnitude. [script 187, Q2; scripts 159/179]

## 4. Why a mathematician might care independently of the physics

- It is the simplest genuinely-Π_∞ invariant spectral problem on a higher-rank
  symmetric space: rank 3, all multiplicities 1, explicit Plancherel measure —
  everything is as computable as such a problem can be, except the trace itself.
- It sits exactly at the junction of three active lines: indefinite/Krein spectral
  triples (Strohmaier; van den Dungen–Rennie), Lorentzian zeta functions and complex
  powers (Dang–Wrochna), and harmonic analysis on semisimple symmetric spaces
  (Plancherel for `SL(4,R)/SO(3,1)`-type spaces). Each supplies a piece; none covers
  the Π_∞ + non-decaying-perturbation + rank-3 combination.
- Any progress is immediately quantitative: residues on `Q` are explicit
  Harish-Chandra integrals, and the target supertrace value −(27/4)R_X is a concrete
  check.

## 5. References

- [S] A. Strohmaier, *On noncommutative and pseudo-Riemannian geometry*,
  J. Geom. Phys. 56 (2006) 175–195, arXiv:math-ph/0110001.
- [vdDR] K. van den Dungen, A. Rennie, *Indefinite Kasparov modules and
  pseudo-Riemannian manifolds*, Ann. Henri Poincaré 17 (2016), arXiv:1503.06916.
- [DW1] N. V. Dang, M. Wrochna, *Complex powers of the wave operator and the
  spectral action on Lorentzian scattering spaces*, J. Eur. Math. Soc. (2023),
  arXiv:2012.00712.
- [DW2] N. V. Dang, M. Wrochna, *Dynamical residues of Lorentzian spectral zeta
  functions*, J. Éc. polytech. Math. 9 (2022) 1245–1292, arXiv:2108.07529.
- Programme-internal certificates: monolith v94 `rem:noncompact-definability`,
  `rem:dang-wrochna-import`, `prop:coupled-nogo`, `prop:noncompact-strM2`; scripts
  `156_noncompact_relative_trace_class.py`, `159_continuum_susy_curvature.py`,
  `179_strm2_no_crack_adversarial.py`, `187_cc_indefinite_trace_definability_closure.py`.
