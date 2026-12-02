# Strong CP: corrected conditional status (v94)

**2026-09-07 correction; supersedes the 2026-06-28 de-noting and forward-prediction verdict.**
The original file and scripts were preserved before repair in
`tmp/whole_construction_repair_2026-09-07/strong_cp/`. The mathematical audit is
registered in `audits/STRONG_CP_REPAIR_REGISTRATION_2026-09-07.md`.

The internal reflection does exchange the two `so(4)` Hodge sectors. This is
useful algebra, but it does not establish a physical strong-CP solution. The
current result is a **conditional tree-level implication**, with the physical
lift, vacuum, determinant-sign branch, phase matching and radiative stability
still open. The previous value `theta-bar ~ 9e-22` is withdrawn as a prediction.

## 1. What the algebra establishes

For `r = diag(-1,-1,-1,+1)`,
`*(r A r^T) = -r (*A) r^T`: conjugation exchanges the self-dual and anti-self-dual
`so(4)` factors. An internal orthogonal conjugation nevertheless preserves
`Tr(F_mn F_rs)`. Reversing the orientation of that internal four-plane does not
reverse the spacetime volume form. The lift to physical spacetime parity, or
to antiunitary time reversal with its different transformation law, must be
specified separately for the independent gauge connection, fermions, scalars,
boundaries, regulator and functional measure.

If the supplied physical parity acts on a Yukawa matrix as `Y -> Y^dagger` in
identified flavour bases, its fixed matrices are Hermitian. This action on the
physical fields is a hypothesis; the internal Hodge calculation does not supply
it. Hermitian Yukawas admit complex mixing and nonzero weak Jarlskog invariants,
but also admit zero mixing and zero Jarlskog. They do not predict the observed CKM
matrix. Mass Hermiticity further requires the relevant scalar vacuum alignment.

## 2. Three invalid implications removed

### Hermitian does not mean a positive determinant product

Take `M_u = diag(-1,2,3)` and `M_d = diag(4,5,6)`. Both are nonsingular Hermitian,
all their singular masses are positive, and
`det(M_u) det(M_d) = -720`. At `theta_gauge=0` and with no additional matched
phase, `theta-bar = pi`, rather than zero. Physical masses are singular values;
positive singular values do not make a Hermitian matrix positive definite.
The anomalous axial change that makes the negative mass positive shifts the
gauge theta convention and preserves theta-bar. Calling the sign a harmless
positive-mass convention was incorrect.

Even genuine parity invariance only implies `theta = -theta mod 2pi` when the
allowed topological charges are integral in the chosen normalization. Both zero
and pi satisfy this equation. Selection of the zero branch and its vacuum is
additional work; the pi branch need not have a CP-preserving vacuum. For quotient
bundles with a different charge lattice, the periodicity itself must be computed.

### Real eta does not mean a trivial or CP-even phase

In a common complex-fermion convention the phase is `exp(-i*pi*eta/2)`. Real
`eta=1/2` gives `exp(-i*pi/4)`, which is complex and nontrivial. A fixed rational
Chern-Simons invariant likewise need not yield unit phase. Opposite eta values
cancel only with the appropriate equal weights, compatible domains and regulator
choices; a pairing of labels alone is insufficient. Other fermion and Pfaffian
conventions have different weights that must be supplied, not inferred from this
illustration. See [Witten, Fermion Path Integrals and Topological Phases](https://arxiv.org/abs/1508.04715).

A nontrivial global phase does not automatically shift QCD theta either. One must
match the full relative phase as a function of the physical gauge background,
separate the quark mass determinant contribution to avoid double counting, and
establish whether a QCD topological character remains. A field-independent
normalization phase is not a QCD theta term. Gate 641's old immunity conclusion
and its claim that the phase input is removable are withdrawn by its dated addendum.

### A bound or ansatz is not a definite prediction

The earlier script substituted `M_R=1e10 GeV` into
`(g_L^2/(16*pi^2)) |J| (m_t^2/M_R^2) log(M_R^2/m_t^2)`.
This returns approximately `8.76e-22` for its supplied inputs, but the script
derived neither that expression as a complete model-dependent bound nor its
saturation. Even a proved upper bound would not become an equality by fixing
`M_R`. The input Jarlskog was measured, not derived. No neutron-EDM exclusion
threshold follows from this substitution.

## 3. Correct conditional theorem

Work in a specified matched low-energy QCD theory with nonsingular quark mass
matrices and an identified topological-charge normalization. Suppose:

1. A physical parity or time-reversal lift, with its correct unitary or antiunitary
   action, is defined on the full physical bundle, domains, regulator and measure.
   The action respects it, and its breaking/matching is explicitly accounted for.
2. The selected vacuum gives Hermitian physical quark mass matrices. This requires
   appropriate Yukawa transformations and scalar vacuum phases; it does not follow
   from Hermitian couplings alone.
3. The vacuum is on `theta_gauge=0 mod 2pi` and `det(M_u)det(M_d)>0` in the same
   anomalous phase convention. This is a sufficient branch choice, not a theorem
   from singular-mass positivity.
4. The complete heavy-sector and eta/CS matching has been evaluated without counting
   the quark determinant twice. Its residual QCD theta character is trivial and
   the required determinant/Pfaffian trivialization exists on the physical category.

Then `exp(i*theta-bar_tree)=1`, hence `theta-bar_tree=0 mod 2pi`, using the convention
`theta-bar=theta_gauge+arg det(M_u M_d)+Delta theta_matched`. The last term is defined
only after such matching; it is not the raw eta invariant. The proof is that each
of these three phase factors is unity under the stated premises. This is the
correct sufficient implication. It is not a derivation of premises 1–4 from the
metric bundle, and alternative compensating branch choices are not ruled out.

## 4. What must now be derived

| Obligation | Concrete closure target |
|---|---|
| Physical parity | Specify its action on spacetime and every physical field and prove the action/measure/domain Ward identity. |
| Branch and vacuum | Derive the relevant vacuum, including scalar phases, and fix the determinant-sign/topological branch. A complex VEV can make a Hermitian Yukawa produce a complex mass determinant. |
| Complete phase | Supply the manifold, all quotient gauge bundles, lifts, self-adjoint domains, regulator signs and multiplicities; compute weighted relative exponentiated eta/CS and its global holonomy, then match its QCD component. |
| Parity breaking | Establish how the physical `g_L`/`g_R` splitting and scalar/fermion thresholds descend from a symmetric parent. Real unequal couplings are CP-even individually but need not preserve an exchanging parity. |
| Radiative matching | Compute `delta theta-bar = delta theta_gauge + Im Tr(M_u^{-1} delta M_u + M_d^{-1} delta M_d) + delta Delta theta_matched`, including vacuum shifts and thresholds in a consistent scheme. |
| Observable | Calculate the QCD-theta contribution and other EDM operators before assigning a neutron-EDM prediction. A nonzero total neutron EDM need not originate from theta-bar. |

In particular, independent gauge instantons are not controlled merely by the
homotopy of the metric fibre or a gravitational instanton action proportional to
`M_Pl^2/Lambda_QCD^2`. Their physical gauge sectors and matching require their own
audit. Likewise, the order and size of radiative theta depend on the completion;
[de Vries et al., Do Minimal Parity Solutions to the Strong CP Problem Work?](https://arxiv.org/abs/2109.01630)
provide a concrete model-specific analysis, rather than a universal one-loop
formula. Complex vacuum phases in left-right models are explicit in
[Zhang et al., General CP Violation in Minimal Left-Right Symmetric Model](https://arxiv.org/abs/0712.4218).

## 5. Verification scope

Corrected script 138 checks internal Hodge exchange, internal trace invariance,
the zero/pi branches, a negative determinant counterexample with positive singular
masses, anomalous phase-convention invariance, the conditional zero branch, a
complex-VEV counterexample, an explicit weak-CP example, eta-phase counterexamples,
weighted cancellation and the first mass-phase variation. Script 641 checks the
phase counterexamples and preserves the distinction between a modulus consumer
and the complete phase. Both emit JSON on `--json` and make no physical closure
claim when their mathematical regression checks pass.
