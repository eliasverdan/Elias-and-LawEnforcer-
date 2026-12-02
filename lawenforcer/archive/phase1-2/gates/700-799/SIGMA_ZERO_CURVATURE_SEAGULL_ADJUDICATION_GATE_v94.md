# Gate 715: programme-derived compact bath IV -- the sigma=0/pm1 curvatures and the plasma-total adjudication (v94)

## 0. Registered question and expected verdict

Gate 713 derived the gauge-tower pair term and left one datum open: the
second-order eigenvalue curvatures \(\kappa_2=d^2\Lambda/dh^2\) of the
\(\sigma=0,\pm1\) transverse branches, which fix the seagull half of the
below-gap constant.  Gate 713 registered two scenarios (compact
\(2g_L^2T^2/9\) if the curvature sum vanishes; flat \(g_L^2T^2/3\) if it
supplies \(g_L^2T^2/9\)) without claiming exhaustiveness.  Gate 715
computes the curvatures from an independent reconstruction of Gate 707's
registered operator family and adjudicates.

The gate asks four deliberately separate questions.

1. Does the algebraic reconstruction of the path fluctuation family
   reproduce Gate 707's registered operator, census, and all three slope
   laws exactly, and Gate 713's exact homogeneous flows?
2. What are the exact projected curvatures \(\kappa_2(n,\sigma)\) of
   every transverse branch?
3. What does the resulting seagull sum converge to, and what is the
   adjudicated compact Drude numerator?
4. What are the registered (not applied) consequences for the
   conductivity, growth rate and rate prefactor?

The preregistered expected verdict is

> **EXIT A -- CURVATURES DERIVED AND PLASMA TOTAL ADJUDICATED: KAPPA2 IS 0, 4-16/(N^2-2)^2 AND 8+4/(N^2-3) ON THE SIGMA=+-2, +-1, 0 BRANCHES; THE SEAGULL SUM IS THREE TIMES THE PAIR TERM; THE COMPACT GAUGE TOTAL IS 4 G^2 T^2/9, TWICE THE FLAT COMPARATOR; THE COMPACT DRUDE NUMERATOR IS OMEGA_PL^2 = 5 G^2 T^2/9; NEITHER GATE-713 SCENARIO HOLDS.**

The compact reaction coordinate is a non-minimal probe: flat
hard-thermal-loop universality fixes minimally coupled self-energies, not
the sphaleron-background vertex, so no theorem is violated by the factor
two.  The consequences \(\sigma_L=10\pi T/(9L)\),
\(\lambda_B=9L/(5\pi TR^2)=(3/5)\times\) Gate 709's value, and a rate
prefactor factor \(3/5\), are registered for a successor gate and **not**
applied here; the collision rate, NLL constant and Landau-density
matching are untouched.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 701, 706, 707, 709, 711, 712, 713 and
714.  The load-bearing roles are:

- Gate 707: the registered operator
  \(P_v(\alpha)=(2L+S+\alpha T)^2+2+2\alpha(2-\alpha)S\mathbin\cdot T\),
  its derivative \(K_v=4L\mathbin\cdot T+2S\mathbin\cdot T+4\), the Gauss
  data \(D=(2L+T)\mathbin\cdot a\) with
  \(P_0=1-D^\dagger(DD^\dagger)^{-1}D\), the three characteristic
  polynomials and slope laws, and the multiplicity rules;
- Gate 701/706: the homogeneous anchors and \(M_h\), \(V(h)=B(1-h^2)^2\);
- Gate 709: the faithful \(m_D^2\) census and `sigma_L`, `lambda_B`;
- Gate 711: the conditional rate whose prefactor the adjudication will
  eventually rescale;
- Gate 712: the fermionic term \(\pi^2RT^2/36\) and the Drude split;
- Gate 713: the pair term, the `dA` identity, the exact linear flows and
  both registered scenarios;
- Gate 714: the fixed-point \(\gamma_1\) and the window.

Exactly one Gate-715 note and one `715_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/sigma0_curvature_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen operator reconstruction

On the right-spin-\(s\) sector \(V_s\otimes W_F\otimes W_T\) (orbital
\(L\), frame spin-one \(F=\)707's \(S\), adjoint isospin \(T\)), with the
background \(A=2c\,T_ie^i\), unit frame \([E_j,E_k]=2\epsilon_{jkl}E_l\),
Weitzenböck Ricci term \(+2\) and field-strength coefficient fixed by the
homogeneous anchors, the reconstructed family is

\[
 K_v(c)=\bigl(4s(s+1)+4+8c^2\bigr)+4L\mathbin\cdot F
 +8c\,L\mathbin\cdot T+(12c-8c^2)F\mathbin\cdot T ,
\]

\[
 K_s(c)=\bigl(4s(s+1)+8c^2\bigr)+8c\,L\mathbin\cdot T,
 \qquad (D_c\lambda)_j=(L_j+cT_j)\lambda\ \hbox{(up to scale)} .
\]

With \(\alpha=2c\) this is **identically** Gate 707's registered
\(P_v(\alpha)\), and \(\partial_h\) at \(h=0\) gives 707's
\(K_v=4+4L\mathbin\cdot T+2F\mathbin\cdot T\).  Frozen consequences the
certificate must verify:

- the sphaleron lattice identity
  \(2s(s+1)+2J(J+1)-2=n^2+\sigma^2-3\) under \(n=2s+\sigma+1\),
  \(J=s+\sigma\), exactly;
- the flat endpoints: \(K_v(0)\) spectra on the flat lattice
  \(m^2+\sigma'^2-1\), and the homogeneous \(s=0\) triple
  \((-2,2,10)\) at \(c=1/2\) with the gauge triple carrying the ghost
  value;
- the critical-point intertwining \(K_v(c)D_c=D_cK_s(c)\) at
  \(c\in\{0,\tfrac12,1\}\) and its failure off-shell;
- \([K_1,K_0]=0\): exact frequency-block preservation;
- the exact reaction flow \(\Lambda_{(1,0)}(h)=2(3h^2-1)\)
  (\(\kappa_2=12\)) and shape flow \(10+6h\) (\(\kappa_2=0\)),
  matching Gate 713's homogeneous theorem.

## 3. Frozen projection and curvature formula

Within each conserved-\(J\) block (dimension \(\nu=3-|\sigma|\) in the
multiplicity space), the Gauss direction is the compressed column
\(d(h)\) of \(D_{c(h)}\) on the scalar branch, and the transverse space is
its orthogonal complement.  Because \(A_0=\Lambda_0\) is scalar on the
block and the projector is rank one, second-order degenerate perturbation
theory closes: for the transverse slope eigenvector \(w\),

\[
 \boxed{\kappa_2=2\langle w|A_2|w\rangle
 -4\,\mathrm{Re}\bigl[\langle w|\dot{\hat d}\rangle
 \langle\hat d_0|A_1|w\rangle\bigr]},
 \qquad
 \dot{\hat d}=P_0\,d_1/\!\;\|d_0\|,
\]

with \(A_1,A_2\) the compressed \(4+4L\mathbin\cdot T+2F\mathbin\cdot T\)
and \(2-2F\mathbin\cdot T\); every \(\Lambda_0\)-dependent projector term
cancels.  Independent check: the longitudinal direction is an exact null
vector of \(H(h)=P(h)K(h)P(h)\), so
\(\mathrm{tr}\,H(h)\) is the exact sum of transverse branches and its
stencil second derivative must equal the formula sum.  The transverse
slopes (eigenvalues of \(P_0A_1P_0\)) must reproduce all three Gate-707
laws on every block with nonzero transverse dimension (the pure-gauge
\((2,\pm1)\) blocks have none), and the Gauss diagonal must complete the
block trace of the force; the Gauss branch is **not** required to match
the scalar slope, because the intertwining holds only at critical points
and its \(O(h)\) failure is exactly the off-shell drift.

## 4. Frozen curvature values

The certificate must derive, for every transverse branch,

\[
 \boxed{
 \kappa_2(n,\pm2)=0,\qquad
 \kappa_2(n,\pm1)=4-{16\over(n^2-2)^2},\qquad
 \kappa_2(n,0,\pm)=8+{4\over n^2-3}}
\]

(the two \(\sigma=0\) branches share one curvature), verified to
\(10^{-9}\) for all blocks with \(s\le8\) and spot-checked beyond.  The
\(\sigma=\pm2\) vanishing is exact stretched-state algebra
(\(\langle F\mathbin\cdot T\rangle=1\)), completing Gate 713's
endpoint argument at operator level.

## 5. Frozen seagull sum and adjudication

With the registered census \(d_T(n,\sigma)\) (Gate 713's weights; the
\((2,\pm1)\) label is the pure-gauge homogeneous block with zero
transverse dimension), the seagull constant

\[
 \chi^{\rm sea}_g(0)\big|_{\rm thermal}
 =\sum d_T\,{\kappa_2\over2}\,{n_B(\beta\omega)\over\omega R^2}
\]

must converge, relative to \(\pi^2RT^2/36\), through the frozen series

> 0.58176, 1.68629, 2.28008, 2.62492, 2.80903, 2.90376, 2.95172, 2.97583

over \(TR=2,5,10,20,40,80,160,320\), monotonically to **3** with
\(1/(TR)\) deviations, while the pair series reproduces Gate 713's digits
exactly.  Hence

\[
 \boxed{\chi^{\rm pair}_g+\chi^{\rm sea}_g\;\longrightarrow\;
 4\cdot{\pi^2RT^2\over36}={\pi^2RT^2\over9}=M_h\,{4g_L^2T^2\over9}},
 \qquad
 \boxed{\omega_{\rm pl}^2\big|_{\rm compact}
 ={g_L^2T^2\over9}+{4g_L^2T^2\over9}={5g_L^2T^2\over9}} .
\]

The compact gauge total is **twice** the flat comparator \(2g_L^2T^2/9\)
and the compact numerator is \(5/3\) of the flat \(m_D^2/3\): neither
Gate-713 scenario holds.  The physical reading is registered: the
reaction coordinate couples through the tower's frequency-modulation and
curvature vertices, not minimally, so hard-thermal-loop universality
carries no theorem for it; the fermionic channel (linear coupling, Gate
712) does match its flat moment, and both facts stand together.

## 6. Frozen consequences (registered, not applied)

With \(\gamma_1\) from Gate 714 and the Drude split,

\[
 \sigma_L={\omega_{\rm pl}^2\over\gamma_1}={10\pi T\over9L},\qquad
 \lambda_B={|\lambda_-|\over\sigma_L}={9L\over5\pi TR^2}
 ={3\over5}\cdot{3L\over\pi TR^2},
\]

so the faithful conductivity rises by \(5/3\), the growth rate and the
Gate-711 rate prefactor fall by \(3/5\), and the window inequalities are
unchanged.  Applying these to the rate chain (Gates 708--711 canon rows
and the predictions ledger) is a successor's task; this certificate only
fixes the numbers and denies application.

## 7. What the result does and does not close

Gate 715 positively establishes: the operator-level reconstruction of
Gate 707's family; the exact curvature laws; the seagull sum; the
adjudicated compact numerator \(5g_L^2T^2/9\); the registered
consequences.

It does not establish: any rate recomputation or canon rescaling of
Gates 708--711; the collision-rate kernel coefficient (sourced, Gate
714); the Landau-density matching (Gate 716's scope); the NLL constant;
any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 8. Registered exits

- **EXIT A -- curvatures derived and plasma total adjudicated:** the
  expected exit above.
- **EXIT N -- sum mismatch:** the curvature laws hold but the seagull
  sum fails to converge to three times the pair term.
- **EXIT O -- structural obstruction:** the reconstruction, a slope law,
  an anchor, the intertwining, or a curvature law fails.
- **EXIT X -- integrity or scope failure.**

## 9. Hard kills

- **K1:** apply the \(3/5\) correction to any canon row, ledger row or
  rate quantity in this turn.
- **K2:** claim flat hard-thermal-loop universality is violated, or
  suppress the non-minimal-vertex reading.
- **K3:** include the \((2,\pm1)\) pure-gauge label or the system modes
  in the bath sums.
- **K4:** use unprojected curvatures for \(\sigma=0,\pm1\), or drop the
  \(\dot{\hat d}\) cross term.
- **K5:** treat the vacuum (coth) part of the seagull as thermal.
- **K6:** average the two \(\sigma=0\) branches with unequal weights.
- **K7:** claim the collision kernel, NLL constant or Landau profile is
  derived.
- **K8:** allow a witness JSON to auto-upgrade this frozen gate.

## 10. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including 707's operator/slope strings and 713's scenario
   strings;
2. the lattice identity and the flat/sphaleron/other-vacuum anchors;
3. the intertwining at all three critical points and its off-shell
   failure;
4. \([K_1,K_0]=0\) and the transverse slopes against all three 707 laws
   for \(s\le8\), with the Gauss diagonal completing the block trace;
5. the closed curvature formula against the trace-stencil check;
6. the three curvature laws to \(10^{-9}\), the exact \(\sigma=\pm2\)
   and reaction/shape values;
7. the endpoint landing of the projected family on flat integers;
8. the pair-series regression against Gate 713's digits and the frozen
   seagull series with its \(1/(TR)\) law;
9. the adjudication algebra (\(4/9\), \(5/9\), neither scenario) and the
   consequence numbers in exact rationals;
10. every scope denial and the absence of applied corrections;
11. reachable A/N/O/X branches with live A derived from evidence, an
    evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 11. Primary-source and scope register

- Gate 707, Section 4 and 16.3: the registered operator family, Gauss
  data, characteristic polynomials and slopes; internal.
- Gate 713: the pair formula, `dA` identity, exact linear flows and the
  two scenarios; internal.
- Gates 709/711/712/714: the census, rate chain, Drude split and fixed
  point; internal.
- Flat hard-thermal-loop values through Gate 708's pinned
  Arnold--Yaffe citation: comparators only.

## 12. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, operator_family, lattice_identity, flat_anchor,
homogeneous_anchor, intertwining, block_preservation, slope_laws,
longitudinal_trace, curvature_formula, trace_check, kappa2_pm2,
kappa2_pm1, kappa2_sigma0, reaction_kappa2, shape_kappa2,
census_note_2pm1, pair_regression, seagull_series, seagull_limit,
gauge_total, compact_numerator, scenario_713_compact,
scenario_713_flat, adjudication, nonminimal_vertex_reading,
sigma_L_consequence, lambda_B_consequence, rate_prefactor_factor,
consequences_applied, collision_rate_derived, nll_computed,
landau_profile_derived, influence_functional_derived,
physical_rate_derived, Gate705_normalization_closed,
S18_RESLINE_closed, S23_RESMEAS_closed, S3_LOR_closed,
S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT A the proposed new row is `S33-GAUGECURV [COND]`, with the
rate-application, collision-kernel, NLL and Landau fields open.

## 13. Canon consequence and next admissible gate

If EXIT A survives evaluation, the restricted canon consequence is:

> The single open datum of Gate 713 is closed by derivation: the
> \(\sigma=0,\pm1\) curvatures are \(8+4/(n^2-3)\) and
> \(4-16/(n^2-2)^2\), the seagull sum is three times the pair term, the
> compact gauge plasma term is \(4g_L^2T^2/9\) -- twice the flat
> comparator -- and the compact Drude numerator is
> \(\omega_{\rm pl}^2=5g_L^2T^2/9\).  Neither Gate-713 scenario holds:
> the sphaleron reaction coordinate is a non-minimal probe.  The
> registered consequences are \(\sigma_L=10\pi T/(9L)\) and
> \(\lambda_B=9L/(5\pi TR^2)\), a \(3/5\) rate-prefactor factor, to be
> applied by a successor gate.

The next admissible gates are the smeared-tower Landau matching (Gate
716) and the rate-chain rescaling gate that applies the \(3/5\) factor
through Gates 708--711's conditional rows.

Do not propagate canon in Gate 715's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 14. Evaluation record

Registration frozen 2026-08-25 (the longitudinal-branch clause was
corrected against the first run before freezing: the Gauss branch is not
required to match the scalar slope, because the intertwining is
critical-point-only, and the pure-gauge \((2,\pm1)\) blocks carry no
transverse branch).  The registration prefix has SHA-256
`c5f6efa59a6f3281e8f229b393901735c4ce61d531aa74254ac387764a1fbe5f`,
pinned inside `scripts/715_sigma_zero_curvature_seagull_adjudication.py`,
which pins the note and script bytes, and the unique canonical payloads,
of Gates 701, 706, 707, 709, 711, 712, 713 and 714.

### 14.1 Registered upstream data

Gate 707's Section 4 registers the operator family
`(2L+S+\alpha T)^2+2` `+2\alpha(2-\alpha)S\mathbin\cdot T`, the force
`K_v=\partial_hP_v(1)=4L\mathbin\cdot T` `+2S\mathbin\cdot T+4`, the Gauss
data `D=(2L+T)\mathbin\cdot a` with
`P_0=1-D^\dagger(DD^\dagger)^{-1}D`, the characteristic polynomials
`(n^2-2)x-2\sigma n` and `(n^2-3)x^2` `-4(n^2-1)(n^2-4)`, and the
\(\sigma=0\) multiplicity `nm_0(n-1)` whose weight splits equally
between the two roots.  Gate 713 supplies the pair limit
`pi^2 R T^2/36 = M_h g_L^2 T^2/9`, the identity
`dA = mult*kappa^2/(4*Lambda*R^2)`, the curvature status
`unregistered; the single open datum of the plasma total`, and the two
scenarios
`sigma0 curvature sum -> 0: omega_pl^2 = 2 g_L^2 T^2/9; sigma_L corrected by 2/3`
and
`sigma0 curvature sum -> g_L^2 T^2/9: omega_pl^2 = g_L^2 T^2/3; flat value recovered`.
Gate 712 supplies `pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling`; Gate
709 the faithful `g^2*T^2`, `2*pi*T/(3*L)` and `3*L/(pi*T*R^2)`; Gate
706 the mass `pi^2*R/(4*g_L^2)`; Gate 711 the conditional
`lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)`; Gate 714 the fixed point at
the declared `g^2*T*L/(2*pi)` with its self-smearing window.

### 14.2 Operator reconstruction

The reconstruction went through exactly.  The sphaleron lattice identity
and the flat-lattice identity (\(Y\)-branches landing on \((2s)^2\),
\((2s+1)^2-1\), \((2s+2)^2\)) hold exactly for \(2s\le60\); the
homogeneous \(s=0\) block is \((-2,2,10)\) with the gauge triple at the
ghost value; the intertwining \(K_vD=DK_s\) holds to \(10^{-9}\) at
\(c=0,\tfrac12,1\) and fails off-shell at \(c=0.3\); the commutator
\([K_1,K_0]\) vanishes; and with the corrected spherical Gauss column
every projected transverse slope reproduces its Gate-707 law to
\(10^{-9}\) across \(s\le8\), the Gauss diagonal completing each block
trace.

### 14.3 Curvatures

The closed perturbation formula agrees with the trace stencil of
\(\mathrm{tr}\,P(h)A(h)P(h)\) on eleven blocks to \(10^{-6}\), and every
branch curvature matches

> \(\kappa_2(n,\pm2)=0\) (stretched-state \(\langle F\cdot T\rangle=1\)),
> \(\kappa_2(n,\pm1)=4-16/(n^2-2)^2\),
> \(\kappa_2(n,0,\pm)=8+4/(n^2-3)\),

with the reaction mode at exactly \(12\) (\(\Lambda=2(3h^2-1)\)) and the
five shapes at exactly \(0\) (\(\Lambda=10+6h\)) -- Gate 713's
homogeneous theorem recovered at operator level.  The projected family
lands on flat-lattice integers at \(h=-1\).

### 14.4 Seagull sum

The pair series reproduces Gate 713's registered digits exactly, the
\((2,\pm1)\) label carries zero transverse weight, and the seagull
series over \(TR=2..320\) is

> 0.58176, 1.68629, 2.28008, 2.62492, 2.80903, 2.90376, 2.95172, 2.97583,

monotone to **3** with deviation ratio 1.997 between \(TR=160\) and
\(320\); the total converges to **4** (3.96635 at \(TR=320\)).

### 14.5 Adjudication

In exact rationals: the compact gauge total is
\(4\cdot\pi^2RT^2/36=\pi^2RT^2/9=M_h\cdot4g_L^2T^2/9\), twice the flat
comparator \(2g_L^2T^2/9\); the compact Drude numerator is
\(\omega_{\rm pl}^2=g_L^2T^2/9+4g_L^2T^2/9=5g_L^2T^2/9\), which is
\(5/3\) of the flat \(m_D^2/3\).  Neither Gate-713 scenario holds: the
\(\sigma=0/\pm1\) curvature sum supplies \(3g_L^2T^2/9\), outside both.
The registered reading: the reaction coordinate couples through
frequency-modulation and curvature vertices, not minimally, so
hard-thermal-loop universality carries no theorem for it, while the
linearly coupled fermionic channel does match its flat moment.

### 14.6 Consequences (registered, not applied)

\(\sigma_L=10\pi T/(9L)\), \(\lambda_B=9L/(5\pi TR^2)=(3/5)\times\)
Gate 709's value, and a \(3/5\) factor on the Gate-711 prefactor, all
held for a successor gate; no canon row, ledger row or rate quantity is
touched in this turn.

### 14.7 Verdict

All twenty-three computed/static checks and ten sourced/written
assertions pass.  The evidence state selects

> **EXIT A -- CURVATURES DERIVED AND PLASMA TOTAL ADJUDICATED: KAPPA2 IS 0, 4-16/(N^2-2)^2 AND 8+4/(N^2-3) ON THE SIGMA=+-2, +-1, 0 BRANCHES; THE SEAGULL SUM IS THREE TIMES THE PAIR TERM; THE COMPACT GAUGE TOTAL IS 4 G^2 T^2/9, TWICE THE FLAT COMPARATOR; THE COMPACT DRUDE NUMERATOR IS OMEGA_PL^2 = 5 G^2 T^2/9; NEITHER GATE-713 SCENARIO HOLDS.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"adjudication":"the sigma=0 curvature sum supplies 3 g_L^2 T^2/9, outside both registered scenarios","block_preservation":"[K1, K0] = 0 exactly","census_note_2pm1":"(2,+-1) is the pure-gauge homogeneous block: zero transverse weight","collision_rate_derived":false,"compact_numerator":"omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3","consequences_applied":false,"curvature_formula":"kappa2 = 2<w|A2|w> - 4 Re[<w|dhat_dot><dhat0|A1|w>]; all Lambda0 projector terms cancel","exit":"A","flat_anchor":"Y-branches land exactly on (2s)^2, (2s+1)^2-1, (2s+2)^2 = m^2+sigma'^2-1","gate":715,"gauge_total":"chi_pair + chi_sea -> 4 x pi^2 R T^2/36 = pi^2 R T^2/9 = M_h * 4 g_L^2 T^2/9","homogeneous_anchor":"s=0: (-2, 2, 10) with the gauge triple at the ghost value; reaction flow 2(3h^2-1); shape flow 10+6h","influence_functional_derived":false,"intertwining":"K_v D = D K_s exactly at c=0, 1/2, 1; fails off-shell at c=0.3","kappa2_pm1":"4 - 16/(n^2-2)^2","kappa2_pm2":"0 exactly (stretched state <F.T>=1)","kappa2_sigma0":"8 + 4/(n^2-3), both branches","lambda_B_consequence":"lambda_B = 9*L/(5*pi*T*R^2) = (3/5) x Gate 709's 3*L/(pi*T*R^2), registered not applied","landau_profile_derived":false,"lattice_identity":"2s(s+1)+2J(J+1)-2 = n^2+sigma^2-3 with n=2s+sigma+1, J=s+sigma, exact for 2s<=60","longitudinal_trace":"Gauss diagonal completes the block trace of the force; the Gauss branch drifts from the scalar slope off-shell","new_row":"S33-GAUGECURV [COND]","nll_computed":false,"nonminimal_vertex_reading":"the reaction coordinate couples through frequency-modulation and curvature vertices; HTL universality fixes minimally coupled self-energies only; the fermionic channel (linear coupling) matches its flat moment","operator_family":"K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T == Gate 707's P_v(alpha), alpha=2c; K_s(c)=4s(s+1)+8c^2+8cL.T","pair_regression":"TR=2: 0.18618; TR=5: 0.53372; TR=10: 0.73521; TR=20: 0.85847; TR=40: 0.92670; TR=80: 0.96266; TR=160: 0.98114; TR=320: 0.99052","physical_rate_derived":false,"rate_prefactor_factor":"3/5 on the Gate-711 prefactor, registered not applied","reaction_kappa2":"12: Lambda(h) = 2(3h^2-1) exactly","scenario_713_compact":"2 g_L^2 T^2/9: does not hold","scenario_713_flat":"g_L^2 T^2/3: does not hold","scope":"sigma=0/pm1 curvature derivation and plasma-total adjudication of the compact sphaleron Drude numerator","seagull_limit":"3 x pi^2 R T^2/36, deviations 1/(TR)","seagull_series":"TR=2: 0.58176; TR=5: 1.68629; TR=10: 2.28008; TR=20: 2.62492; TR=40: 2.80903; TR=80: 2.90376; TR=160: 2.95172; TR=320: 2.97583","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","shape_kappa2":"0: Lambda(h) = 10+6h exactly","sigma_L_consequence":"sigma_L = omega_pl^2/gamma_1 = 10*pi*T/(9*L), registered not applied","slope_laws":"projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3)): all Gate-707 laws reproduced","trace_check":"sum of formula curvatures equals the stencil of tr(P A P) per block"}
```

### 14.8 Certificate record

- registration-prefix SHA-256: `c5f6efa59a6f3281e8f229b393901735c4ce61d531aa74254ac387764a1fbe5f`;
- evaluation-proof SHA-256: `9602ab9bef743a8340413c5b2b457e3680e871decce0516a4332f4a78229cbe8`;
- script SHA-256: `def83d7292c4ced7e458f41ad0065c769e3e1d4d869ab54b97a8b0afbf6ef416`;
- payload SHA-256: `33ce1b2fcfbab846acbb1fd18c2502fef377f6a7eca2bc19ff0bf3e898d26cd1`;
- common semantic ID: `sc715-33ce1b2fcfbab846acbb`;
- certificate totals: **23/23 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **EXIT A -- CURVATURES DERIVED AND PLASMA TOTAL ADJUDICATED: KAPPA2 IS 0, 4-16/(N^2-2)^2 AND 8+4/(N^2-3) ON THE SIGMA=+-2, +-1, 0 BRANCHES; THE SEAGULL SUM IS THREE TIMES THE PAIR TERM; THE COMPACT GAUGE TOTAL IS 4 G^2 T^2/9, TWICE THE FLAT COMPARATOR; THE COMPACT DRUDE NUMERATOR IS OMEGA_PL^2 = 5 G^2 T^2/9; NEITHER GATE-713 SCENARIO HOLDS**.
