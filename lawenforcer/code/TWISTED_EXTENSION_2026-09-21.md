# A concrete geometric extension fails the vacuum and kinetic tests

The minimal full-grading twist does not rescue the proposed dynamical theory with the bosonic action tested here. We derived an actual family of new fluctuations, including their spacetime kinetic terms. Six additional physical shape directions have negative Euclidean kinetic coefficients. The only nonzero Standard-Model-preserving, Lorentz-invariant selfadjoint scalar stationary branch retains the previous six negative shape curvatures. Both are necessary-test failures; a Higgs-mass fit or quantum running on this branch would not establish a viable theory.

This is a result about one specified extension and its two-derivative spectral-action expansion. It is not a no-go theorem for every twisted action, every new matter representation, or every non-selfadjoint phase. The exact positive-cutoff action is not claimed to be unbounded.

The frozen protocol and full results are in [RESULTS_2026-09-21_twisted_extension.md](RESULTS_2026-09-21_twisted_extension.md). The calculations are reproducible from [scripts/twisted_extension.py](scripts/twisted_extension.py) and [scripts/twisted_extension_scope.py](scripts/twisted_extension_scope.py). The successful logs contain 26 and 7 exact checks respectively. Mathematical checks passing here certify physical failures.

## 1. What was extended, and why

The original finite algebra is the real algebra

\[
 A_F=M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R.
\]

Keep its fermion representation, grading \(\gamma_F\), and seed Dirac operator. On the product with Euclidean spacetime use

\[
 \Gamma=\gamma_5\otimes\gamma_F,\qquad
 \pi(a_+,a_-)=\Pi_+\pi(a_+)+\Pi_-\pi(a_-),\qquad
 \Pi_\pm=(1\pm\Gamma)/2,
\]

and the flip \(\rho(a_+,a_-)=(a_-,a_+)\). This is the minimal algebra doubling associated with a grading. Its motivation exists independently of our vacuum problem. The construction and its limitations are reviewed in [Filaci and Martinetti, sections 4–5](https://arxiv.org/html/2301.08346v2). The preceding research round already checked bounded twisted commutators and the failure of full twisted first order for the diagonal Pati–Salam seed. Here first order remains relaxed.

Use the normalized, two-sided twisted fluctuation

\[
 \sum_i a_i\rho(b_i)=1,\qquad
 D_{\mathcal P}=\sum_{i,j}a_i\widehat a_j D\widehat b_j b_i,
 \qquad\widehat a=JaJ^{-1}.
\]

This includes the quadratic correction; omitting it would change the field space. The normalization and two-sided action are justified by [Martinetti and Zanchettin, section 5](https://arxiv.org/html/2103.15643v1). Our finite tensors are explicitly over the real algebra, so no complexification of the quaternionic factors is assumed.

For the bosons the tested choice is

\[
 S_B=\operatorname{Tr} f(D_{\mathcal P}^{\dagger}D_{\mathcal P}/\Lambda^2),
 \qquad f\geq0,
\]

with positive moments. If \(D' =\rho(U)DU^\dagger\) for a unitary lifted gauge transformation, then

\[
 D'^\dagger D'=U D^\dagger D U^\dagger.
\]

Thus this is a direct positive, gauge-invariant extension of the usual spectral trace. This argument motivates the choice but does not make it unique. On selfadjoint configurations it coincides with \(\operatorname{Tr}f(D^2/\Lambda^2)\). We do not infer a Lorentzian action or the physical fermion prescription from this identity. The literature itself leaves the general twisted bosonic action unsettled.

## 2. The new scalar directions really exist

Write \(D_M(X)\) for the old pure-Majorana operator built from

\[
 H(X)_{Ia,Jb}=X_{Ja}X_{Ib},\qquad X\in M_{4\times2}(\mathbb C).
\]

There is a constructive normalized twisted perturbation with

\[
 D_{\mathcal P}=-i\gamma^\mu\partial_\mu+
 \begin{pmatrix}A&0\\0&B\end{pmatrix}_{\mathrm{spin}},
 \qquad A=D_M(X_+),\qquad B=-D_M(X_-),
\]

where \(X_+\) and \(X_-\) can be chosen independently. Each spin block occurs twice. Both internal blocks are Hermitian, real under the finite real structure, and odd under the finite grading.

Here is a section of the perturbation map. Let \(E_C,E_L,E_R\) be the three finite central projectors, and write \((s,a)\) for \(a\) in algebra copy \(s\). Start with

\[
 \sum_{s=\pm1}\sum_{K=C,L,R}(s,E_K)\otimes(-s,E_K).
\]

For \(X_+\) choose \(s=-1\); for \(X_-\) choose \(s=+1\). For columns \(j=0,1\), set \(q_0=1\), \(q_1=-\epsilon\), where \(\epsilon=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), and choose the colour matrix \(n_j\) with only its lepton row nonzero, equal to column \(j\) of \(X\), transposed. Add

\[
 (s,q_{j,R})\otimes(-s,n_{j,C})+
 (-s,n_{j,C}^{\dagger})\otimes(s,q_{j,R}^{\dagger}).
\]

The added weak-colour products vanish under twisted normalization. The two-sided action gives exactly the two composites above; the surviving seed Dirac-Yukawa blocks are zero on this section. There are 14 terms, as printed by `T1_constructive_tensor_terms` in the main log.

This remains a valid local section when the entries of \(X_\pm\) vary with position. The terms \(\sum\rho(a_i)\partial_\mu b_i\) vanish by the same disjoint-central-sector products, and their opposite-algebra partners vanish too. Consequently these scalar variations do not force a hidden spacetime connection. Checks `T1_moving_shape_image` and `T1_local_shape_section_has_zero_induced_connection` certify an explicit varying shape direction; the central-support argument applies to all entries.

This constructs a sufficient physical test subspace. It does not pretend to classify every twisted field.

## 3. Deriving the action from the full differential operator

Set

\[
 S=(A+B)/2,\qquad P=(A-B)/2,
 \qquad D=-i\gamma^\mu\partial_\mu+S+\gamma_5P.
\]

The old restriction is \(S=0\), \(P=D_F\). When \(S\neq0\), \(D^2\) has a first-order differential term. Treating it as simply \(-\partial^2+D_F^2\) would miss the decisive signs.

With \(D^2=-(\partial+\omega)^2-E\), direct completion gives

\[
 \omega_\mu=i\gamma_\mu S,
\]

\[
 E=3S^2-P^2-\gamma_5\{S,P\}
       +i\gamma^\mu\gamma_5\partial_\mu P,
\]

\[
 \Omega_{\mu\nu}=i\gamma_\nu\partial_\mu S
       -i\gamma_\mu\partial_\nu S
       -[\gamma_\mu,\gamma_\nu]S^2.
\]

In flat space, after integrating total derivatives away, the relevant heat-kernel traces are \(\operatorname{Tr}E\) and \(\operatorname{Tr}(E^2/2+\Omega_{\mu\nu}\Omega_{\mu\nu}/12)\). These follow from [Vassilevich, equations (4.27)–(4.28)](https://arxiv.org/html/hep-th/0306138). We assume a closed space or boundary conditions under which the integrated total derivatives vanish.

The Clifford calculation, retaining the noncommutativity of \(S\) and \(P\), gives

\[
 \operatorname{Tr}E=4\operatorname{tr}(3S^2-P^2),
\]

\[
 a_{4,\mathrm{constant}}\ \propto\
 2\operatorname{tr}(S^4+P^4-4S^2P^2+2SPSP)
 =2\operatorname{tr}(ABAB),
\]

\[
 a_{4,\mathrm{derivative}}\ \propto\
 2\operatorname{tr}\big[(\partial_\mu P)^2-(\partial_\mu S)^2\big].
\]

The trace on the right is internal; the one on the left includes spin. The main script derives these as universal polynomials in noncommuting words with exact Clifford-matrix coefficients, rather than testing only commuting examples. The printed coefficients are under `T2_trace_E`, `T2_trace_a4_constant`, and `T2_trace_a4_two_derivative`.

Normalize positive coefficients \(c_2,c_4\) to recover the old potential on \(A=-B=D_F\). The result is

\[
 \boxed{V=\frac{c_2}{2}\operatorname{tr}(A^2+B^2+4AB)
              +c_4\operatorname{tr}(ABAB)}
\]

and

\[
 \boxed{K=c_4\operatorname{tr}\big[(\partial P)^2-(\partial S)^2\big]
             =-c_4\operatorname{tr}(\partial A\,\partial B).}
\]

In particular the restriction has \(V=c_4\operatorname{tr}D_F^4-c_2\operatorname{tr}D_F^2\), and \(K=c_4\operatorname{tr}(\partial D_F)^2\). This fixes the kinetic convention used here; it should not be confused with an earlier freely normalized half-trace convention.

## 4. The kinetic obstruction survives removal of gauge directions

At \(X_+=X_-=rX_0\), with \(X_0=e_\ell e_0^T\), consider

\[
 Y\in\{e_i e_1^T,\ i e_i e_1^T:\ i=1,2,3\}.
\]

The common variation \(\delta X_+=\delta X_-=Y\) varies \(P\). The relative variation \(\delta X_+=Y,\delta X_-=-Y\) varies \(S\). If \(V_Y=dD_M(rX_0)[Y]\), then

\[
 \operatorname{tr}(V_YV_Z)=4ar^2\delta_{YZ},
 \qquad a=\operatorname{tr}(R^\dagger R)>0.
\]

Consequently the kinetic metric on these twelve real directions, using \(K=\tfrac12G_{ij}\partial\xi_i\partial\xi_j\), is

\[
 G=8c_4ar^2\operatorname{diag}(I_6,-I_6).
\]

The main run prints eigenvalues +8 six times and -8 six times at \(c_4=a=r=1\). The scope run prints the three-family tangent norm \(72r^2=4ar^2\), with \(a=18\). The formula follows for every nonzero family matrix by factoring its positive trace norm.

These relative directions cannot be removed by gauge transformations. At the rank-one background a gauge tangent has the form \(L D_0+D_0 R\), so each nonzero Majorana entry touches the original neutral row or column. The shape tangent changes both the colour and right-isospin indices and has neither endpoint on that neutral slot. It is therefore trace-orthogonal to every such gauge tangent. The script also checks all 44 generators of the full doubled unitary algebra, before unimodularity: all 528 complex pairings vanish (`T3_gauge_orthogonality_complex_pairings`).

This is a negative principal subspace of the kinetic form. Couplings to further dynamical fields cannot make the full form positive when those further variations are set to zero. Removing it would require an additional constraint, a changed action, or a different interpretation of physical fields. None has been derived as part of this candidate.

**P1 FAIL.** This is a Euclidean two-derivative sign obstruction to the proposed ordinary scalar effective theory. It is not an asserted theorem about a Lorentzian action that has not been constructed.

## 5. Nonzero new neutral backgrounds do not stabilise the vacuum

For a Lorentz-invariant vacuum, vector backgrounds vanish. With the fixed seed, algebra multiplication preserves its finite block support and family matrices. Dirac-Yukawa blocks transform as weak doublets and must vanish in an exactly Standard-Model-preserving high-scale phase. The only possible selfadjoint scalar background is therefore a Majorana amplitude in each spin block.

This last assertion has a simple exhaustive check: the eight right-handed hypercharges are

\[
 (2/3,-1/3,2/3,-1/3,2/3,-1/3,0,-1).
\]

In a symmetric Majorana matrix an entry is neutral only when the two charges sum to zero. Only the neutrino-neutrino entry qualifies. Check `T5a_unique_complex_neutral_symmetric_slot` finds precisely that one complex slot. No family matrix other than the fixed \(R\) can arise, because the algebra acts trivially on families. Both complex amplitudes below are reachable by the construction in section 2.

Thus let \(A\) have neutrino Majorana block \(\alpha R\), and let \(B\) have block \(-\beta R\). Define

\[
 a=\operatorname{tr}(R^\dagger R)>0,\quad
 b=\operatorname{tr}[(R^\dagger R)^2]>0,\quad
 C=c_2a,\quad L=c_4b.
\]

The derived potential is

\[
 V=C\big(|\alpha|^2+|\beta|^2-4\operatorname{Re}(\alpha\beta^*)\big)
       +2L\operatorname{Re}[(\alpha\beta^*)^2].
\]

The main script verifies this directly for a noncommuting complex three-family control with \(a=18,b=194\). The trace factorisation gives the displayed formula for arbitrary nonzero symmetric \(R\).

Write \(|\alpha|=\rho\), \(|\beta|=\sigma\), and their phase difference as \(\delta\). At a stationary point with both amplitudes nonzero,

\[
 \rho\partial_\rho V-\sigma\partial_\sigma V
       =2C(\rho^2-\sigma^2)=0.
\]

Hence \(\rho=\sigma\). Angular stationarity is

\[
 4\rho\sigma\sin\delta\,[C-2L\rho\sigma\cos\delta]=0.
\]

If \(\sin\delta\neq0\), substitution into radial stationarity gives \(C(\cos\delta-1)/\cos\delta=0\), a contradiction. The case \(\cos\delta=0\) is already excluded by the angular equation since \(C>0\). The anti-aligned branch would require \(\rho^2=-3C/(2L)<0\). A single zero amplitude is not stationary unless both vanish. The origin has an allowed aligned direction along which the potential decreases.

The complete nonzero stationary branch in this neutral selfadjoint scalar sector is consequently

\[
 \alpha=\beta,\qquad |\alpha|^2=\frac{c_2a}{2c_4b}.
\]

It is exactly the untwisted branch. Put \(\alpha=\beta=r^2\) after choosing its phase. Along the reachable common shape variation \(X_+=X_-=rX_0+\varepsilon Y\),

\[
 V(\varepsilon)=2c_4b(r^4+\varepsilon^4)^2
                  -2c_2a(r^2+\varepsilon^2)^2,
\]

so

\[
 \left.\frac{d^2V}{d\varepsilon^2}\right|_0=-8c_2ar^2<0.
\]

There are six such real directions. The main log prints -16 for each at \(c_2=2,c_4=a=r=1\); the scope log gives \(-144c_2r^2\) for \(a=18\). Unlike the new relative directions, these common directions have positive kinetic coefficients, so the instability is not a sign convention for the kinetic term.

**P2 FAIL.** Nonzero extra neutral backgrounds were allowed and solved for; they do not yield a stable alternative in this scalar sector. This is stronger than merely checking that the old vacuum remains a saddle when all new fields are artificially set to zero.

As an additional diagnostic, the allowed ray \(\alpha=\rho,\beta=i\rho\) has

\[
 V=2C\rho^2-2L\rho^4.
\]

The quartic truncation is not globally bounded on this ray. Positivity of the exact spectral trace does not imply positivity of every term in its asymptotic expansion; this calculation does not extend the truncated runaway to the exact action at arbitrarily large fields.

## 6. What this establishes for the programme

| Test | Result | Consequence |
|---|---|---|
| Geometric motivation independent of the desired stabiliser | Present: minimal grading twist | A meaningful candidate, not a fitted scalar potential |
| New fields are actual normalized fluctuations | PASS | Their adverse signs cannot be dismissed as invented field directions |
| Positive physical scalar kinetic form through a4 | FAIL | The proposed conventional effective theory is not healthy |
| Stable neutral high-scale selfadjoint vacuum through a4 | FAIL | No vacuum on which to base the proposed Higgs matching |
| Realistic masses, full Pati–Salam running, thresholds and quantum stability | NOT REACHED | No physical predictions claimed |

The hoped-for stabilising interaction has not been derived by this extension in a viable way. Restoring equality of the two sectors by hand removes the new wrong-sign directions but returns the old saddle. Adding a positive determinant interaction by hand would again leave its origin unexplained.

The appropriate research conclusion is that the geometrical organisation remains a separate achievement, while dynamical naturalness is still unestablished. This calculation eliminates a concrete economical repair within the specified action and approximation. It does not establish that no independently motivated extension can work. A different bosonic functional, a derived constraint, or genuinely different matter content would constitute a new hypothesis with its own physical tests; it should not be presented as a consequence already obtained here.

## 7. Reproducibility and scope

- Main run: `results/twisted_extension_run1_output.txt`, 26 exact checks, no repairs. Intermediate record: `results/twisted_extension.json`.
- Scope run: `results/twisted_extension_scope_run2_output.txt`, 7 exact checks. Intermediate record: `results/twisted_extension_scope.json`.
- Scope run 1 had a script defect in its final equality assertion: a factored polynomial was compared structurally with an expanded polynomial. The fix compares their expanded difference with zero. The failed log, source snapshot and JSON are retained; no physical formula or frozen prediction changed.
- The original frozen prefix hash is `f174d3d1443f93a2fec0d68ade6c12cd26fc3bbf59d83ce726566a311c766982`; the prefix through the scope protocol is `84116a84c9a4dd63b354ded9d07da957fa3e75ca5794834c7361dbf80211f5c7`.
- The proof uses flat Euclidean spacetime, positive cutoff moments, the displayed action, the expansion through a4, the original seed support, and Lorentz-invariant selfadjoint neutral backgrounds. It does not classify all non-selfadjoint phases, curved or Lorentz-breaking vacua, other bosonic actions, or the full nonlocal spectral action.
- No manuscripts, canonical files, numbered gates or prediction ledgers were changed. No promotion is proposed.
