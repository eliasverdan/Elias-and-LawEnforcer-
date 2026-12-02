# SC239 — Moment reduction and local cancellation of the modular anomaly

Date: 2026-07-14  
Status: on the committed field content the SC236 modular anomaly reduces to ONE tetrahedral scalar and is cancelled by ONE local channel-diagonal polynomial counterterm; ordinary gauge/BRST variation closes; SC236's "new twisted theory" requirement is DOWNGRADED at the committed one-loop model level  
Verification: `scripts/239_modular_anomaly_counterterm.py` (32/32)

## Question

SC236 proved `δ_K Φ_h(X) = Tr([h,K]X) ≠ 0` for generic local channel
transitions and concluded that keeping the noncompact fibre would require a
new twisted gauge dynamics.  That statement quantifies the anomaly on ALL
of `B(H)`.  The committed theory never probes all of `B(H)`: by SC234 the
five-term coefficients are fibre-constant, `Q₁ = {D₀,B}` is affine in λ,
and hence every observable entering the committed quadratic (one-loop)
functional has **fibre-degree ≤ 2** in λ.  SC239 evaluates the anomaly
exactly there.

## 1. Exact modular algebra (rational arithmetic)

On the four-channel model with `h = diag(ρ_a)` (exact `Fraction`
computations with distinct rational stand-in densities):

1. pointwise KMS: `Φ_h(AB) = Φ_h(B σ_{-i}(A))`, `σ_{-i}(A) = hAh⁻¹`;
2. the twisted commutator `[K,X]_σ = KX − Xσ_{-i}(K)` satisfies
   `Φ_h([K,X]_σ) = 0` **identically** — so the anomaly of the ordinary law
   is exactly the twist defect: `Φ_h([K,X]) = Φ_h(X(σ_{-i}(K) − K))`;
3. Wess–Zumino consistency holds exactly:
   `A(K₂;[K₁,X]) − A(K₁;[K₂,X]) = A([K₂,K₁];X)`;
4. the anomaly is a manifest channel coboundary:
   `[h,K]_{ab} = (ρ_a − ρ_b)K_{ab}`;
5. channel-diagonal (centralizer) generators are anomaly-free.

## 2. Non-rescues (SC236's structural core stands)

* **h-unitary re-realization fails.**  `U = h^{-1/2}Vh^{1/2}` with `V`
  orthogonal satisfies `UᵀhU = h` exactly, yet `Φ_h(UXU⁻¹) ≠ Φ_h(X)`:
  a weight is invariant only under its centralizer, never under a
  re-metrized copy of the gauge group.  (Guards against a tempting wrong
  argument; verified exactly.)
* **No constant Krein/fundamental symmetry implements the twist**
  (hypothesis "the committed J/GHP data is secretly σ_{-i/2}", literal
  form): the required conjugation weights `(ρ_a/ρ_b)^{1/2}` are
  λ-dependent (ratios 0.73 vs 2.80 at two sample points), a constant `J`
  cannot produce them.

## 3. Moment reduction (the committed anomaly is three numbers, two of them zero)

With any Weyl-invariant even regulator `w(λ) = (|λ|²+1/2)^{-k}` (k = 6
used; the committed m = 5,7 resolvent-power and heat regulators are of
this class), the regularized anomaly on degree-≤N fields only sees the
w-moment differences of the densities through degree N:

\[
A(K;X)=\sum_{a\neq b}K_{ab}\,
 \Bigl[\;X^{(0)}_{ba}D^{(0)}_{ab}
 + X^{(1)}_{ba}\!\cdot\!D^{(1)}_{ab}
 + X^{(2)}_{ba}\!:\!D^{(2)}_{ab}\Bigr],
\qquad
D^{(n)}_{ab}=\int w\,(\rho_a-\rho_b)\,\lambda^{\otimes n}.
\]

* **Degree 0 vanishes exactly**: `∫wρ_a` is channel-independent by Weyl
  transitivity (`ρ_{w(a)}(wλ) = ρ_a(λ)`, S₄ transitive on the four odd
  M-characters, w and dλ invariant).  Numerically 2.6e-11 vs tensor scale
  4.9e-4.
* **Degree 1 vanishes exactly**: ρ_a and w are even under λ → −λ.
* **Degree 2 is one scalar.**  `T_a = ∫wρ_a λλᵀ` is invariant under the
  S₃ stabilizer of channel a, whose invariant symmetric 2-tensors on the
  3D hyperplane are `span{I, P_a}` (`P_a` = projector onto the hyperplane
  image of the channel axis `e_a`; the four axes form a regular
  tetrahedron, `Σ_a P_a = (4/3)I`).  S₄-transitivity forces universal
  α, β:  `T_a = αI + βP_a`, hence **exactly**

\[
D^{(2)}_{ab}=\beta\,(P_a-P_b),
\qquad
\beta = -5.454752(1)\times10^{-4}\;\;(k=6,\ \mathrm{gap}=1/2).
\]

  All six pairs agree (spread 1.2e-6 relative; structure residual ≤ 5e-6,
  collapsing 400× under u-grid refinement; traceless as required since
  `|λ|²` is Weyl-invariant).  The difference moments were computed with
  the SC238 telescoping tube-adapted integrator.

## 4. The local counterterm

Let `v̂_a` be the unit channel axes and

\[
\Gamma_{\rm ct}[X]
 = c\int w(\lambda)\sum_a (\hat v_a\!\cdot\!\lambda)^2\,X_{aa}(\lambda)\,
   d^3\lambda,
\qquad
c=-\frac{15\,\beta}{2M_4},
\quad
M_4=\int w\,|\lambda|^4 d^3\lambda
 = \frac{12\pi^2}{512\,g^{5/2}}\Big|_{g=1/2}=1.30853704\ (\text{exact Beta}),
\]

numerically `c = 3.12644e-3`.  By isotropy of `w d³λ`,
`∫w(q_a−q_b)λλᵀ = (2cM_4/15)(P_a−P_b)` (verified against the exact Beta
value), the degree-0 moments of `q_a − q_b` vanish because `|v̂_a| = 1`,
and degree 1 vanishes by parity.  Hence the corrected density `ρ_a + q_a`
has channel-independent w-moments through degree 2, and

> **δ_K (S_reg + Γ_ct) = 0 for every constant gauge generator K and every
> field of fibre-degree ≤ 2 — exactly.**

Verified on random K and random degree-≤2 fields: bare anomaly −9.78e-4,
corrected 1.4e-8 (suppression ×69,279, quadrature-limited; the analytic
cancellation is exact).  `Γ_ct` is channel-diagonal and polynomial-quadratic
in λ: a **local second-order fibre-differential insertion**, one number per
channel up to an irrelevant common shift — a textbook Wess–Zumino local
counterterm.  With the anomaly cancelled for all K, the exact WZ identity
of §1 makes the ordinary BRST descent close on the committed field space.

**General N.**  The same mechanism extends verbatim: taking
`q_a = −Π^w_N(ρ_a)` (the w-weighted L² projection of ρ_a onto polynomials
of degree ≤ N) matches all moments through degree N; at k = 6 all needed
moments exist through N = 4 (differences by wall-localization, absolute
counterterm moments by power counting).  The SC236 no-go is the N → ∞
limit: ρ_a is transcendental, so no local counterterm works for all of
`B(H)` at once — but no committed functional ever asks for that.

## 5. Programme consequences

1. **SC236's verdict is downgraded on the committed dynamics.**  The
   "modular rescue requires a new twisted theory" conclusion applies to
   the generic (all-of-B(H), unregularized) statement.  On the committed
   five-term one-loop functional the modular anomaly is finite (SC238),
   wall-supported, reduces to the single tetrahedral scalar β, and is
   removed by one local counterterm within ordinary gauge/BRST dynamics.
2. **Hypothesis (C) — "gauge-covariant quantizability forces the compact
   branch" — FAILS as a selector at this level.**  The 224→236 chain does
   not upgrade SC224's "additionally imposed" compactness into a derived
   selector via gauge covariance: covariance is restorable locally.  The
   compact-quotient branch retains its independent motivations (ordinary
   trace-class calculus, SC229/234 affiliation for measuring individual
   transitions, CC normalization), but it is NOT forced by the anomaly.
   Recorded as a first-class negative result.
3. **What still stands unchanged:** the SC228 trace obstruction and
   SC229 affiliation no-go (expectation values of individual channel
   transitions still have no common-trace extension); the SC234 ordinary
   relative-compactness no-go and the p>3 / p>13/3, m=5/7 thresholds; the
   identity's infinite weight (the absolute cosmological term remains
   unnormalized on the noncompact branch — the σ-boundary-datum verdict is
   reinforced); the walls sc.155/118 and the CC no-go chain.
4. **The twisted structure exists but is optional.**  `Φ_h([K,X]_σ) = 0`
   is exact (Connes–Moscovici-type twist); it is not needed for the
   committed sector, and its literal Krein implementation is refuted (§2).

## 6. Open / caveats

* Model level (four-channel algebra over 𝔞*), matching SC236's own
  formulation.  Operator-level promotion — ess-self-adjointness of the
  coupled operators and all-order covariant-regulator variations (the
  regulator w was held at its vacuum value; its own gauge variation enters
  beyond one loop) — remains open, in the sc.216–223 caveat style.
* β is regulator-dependent (as any WZ counterterm coefficient); the
  cancellation mechanism (Weyl transitivity + parity + tetrahedral
  structure + moment matching) is regulator-class-independent.
* The KMS⟹orientation unification (Task 5 of the session plan) was not
  attempted; it remains a candidate follow-up on the compact branch.
