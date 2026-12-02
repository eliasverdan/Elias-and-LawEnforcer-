# Gate 711: overdamped Langer--Kramers assembly of the compact sphaleron rate (v94)

## 0. Registered question and expected verdict

Gates 694 and 706--710 built every piece of an activated transition rate for
the compact sphaleron of the Gate-604 benchmark: the barrier
\(B=\pi^2/(8g_L^2R)\) and reaction mass (Gate 706), the overdamped growth
\(\lambda_B=|\lambda_-|/\sigma_L\) of a declared Bödeker bath with the
faithful conductivity (Gates 708--709), and the regulator-independent static
one-loop determinant with its exact mode bookkeeping (Gate 710).  Gate 710's
Section 13 names the next admissible gate: assemble the overdamped
Langer--Kramers prefactor and confront the plateau.

Gate 711 asks three deliberately separate questions.

1. Is the finite-dimensional Langer--Goldstone formula for an overdamped
   \(G\)-equivariant escape, with a saddle orbit of higher dimension than the
   well orbit, exactly the asymptotic rate?  It is tested against an exactly
   computable mean-first-passage integral.
2. On the gauge quotient, does the Faddeev--Popov density reproduce the
   orbit-volume factor of that formula, so that the stratum jump
   \(13\to10\) enters the rate as the \(L^2\) orbit volume rather than as a
   declared normalization?
3. What is the resulting conditional compact sphaleron rate, is it
   dimensionally consistent and \(\mu\)-independent, and do the window and
   plateau-separation conditions hold?

The preregistered expected verdict is

> **EXIT R -- CONDITIONAL COMPACT SPHALERON RATE: LANGER--GOLDSTONE PREFACTOR EXACT, ORBIT VOLUME FIXED BY THE FRICTION METRIC, DIMENSIONLESS AND MU-INDEPENDENT ASSEMBLY; BATH DECLARED, NLL AND TWO-LOOP OPEN.**

This exit is positive at leading log and one loop, conditional on the
Gate-708 declared bath.  It derives the prefactor structure and the rate
formula.  It does **not** derive the bath from the programme, a
next-to-leading-log coefficient, two-loop static matching, or a numerical
value without the benchmark's \((g_L,T,R)\).

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 694, 700, 701, 706, 708, 709 and 710.  The
load-bearing roles are:

- Gate 694: \(E_{\rm sph}\), \(\lambda_-=-2/R^2\), the thimble factor, the
  Morse-one window \(\beta<\sqrt2\pi R\) and \(\Delta CS=1/24\);
- Gate 700: the orbit dimensions \(8\to11\) and the reference
  \(\operatorname{Vol}(SO(3))=8\pi^2\) for the \(-2\operatorname{tr}\) metric;
- Gate 701: the orbit Gram \((2/R^2)I_3\) and the residual normalization
  \(\operatorname{Vol}(SO(3))/(2\pi\hbar)^{3/2}\);
- Gate 706: \(B\), \(M_h\), \(\Omega_b^2=2/R^2\) and the zero equilibrium net
  flux;
- Gate 708: \(\lambda_B=M_h\Omega_b^2/\Gamma_h\), the window
  \(2\pi/L\ll y\ll1\) and the declared bath;
- Gate 709: \(\sigma_L=2\pi T/(3L)\), \(\lambda_B=3L/(\pi TR^2)\);
- Gate 710: \(L_T=-1.7232\), \(L_s=-0.4096\) at \(\mu=1/R\), the relative
  zeta values \(-4,0,-1,0\) and \(F_{A_0}(m_DR)\to-\pi/(192m_DR)\).

Exactly one Gate-711 note and one `711_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/derived_bath_rate_witness.json` may be present; its appearance
makes this certificate EXIT X.

## 2. Frozen Langer--Goldstone theorem and its exact test

Let \(\gamma\dot x=-\nabla V+\xi\), \(\langle\xi\xi\rangle=2\gamma T\), on
\(\mathbb R^N\) with \(V\) invariant under a compact group \(G\) acting by
isometries, a well orbit \(O_W\) of dimension \(n_W\), a saddle orbit
\(O_\sharp\) of dimension \(n_\sharp\) with exactly one negative Hessian
eigenvalue \(\lambda_-\) transverse to the orbit, and barrier \(B\).  Then,
as \(\beta B\to\infty\),

\[
 \boxed{\Gamma={\lambda_+\over2\pi}\,
 {\operatorname{Vol}(O_\sharp)\over\operatorname{Vol}(O_W)}\,
 (2\pi T)^{(n_W-n_\sharp)/2}
 \Bigl({\det{}'H_W\over|\det{}''H_\sharp|}\Bigr)^{1/2}e^{-\beta B}},
 \qquad
 \lambda_+={|\lambda_-|\over\gamma},
\]

with primes removing orbit zero modes and the double prime also the
negative mode.  The frozen exact test is the \(SO(4)\)-invariant radial
potential \(V(r)=\tfrac12r^2-\tfrac14r^4+\tfrac1{30}r^6\) on \(\mathbb R^4\)
(\(n_W=0\), \(n_\sharp=3\), \(\operatorname{Vol}(O_\sharp)=2\pi^2r_b^3\)),
whose exact mean first-passage rate is

\[
 \Gamma_{\rm exact}^{-1}={\gamma\over T}\int_0^{r_{\rm abs}}dr\,
 {e^{\beta V(r)}\over r^3}\int_0^rdr'\,r'^3e^{-\beta V(r')},
\]

\(r_{\rm abs}\) the second minimum.  The certificate must find
\(\Gamma_{\rm Langer}/\Gamma_{\rm exact}=1+c/(\beta B)+\dots\) with the
linear extrapolation in \(1/\beta B\) equal to one within \(2\times10^{-3}\),
and must repeat the test with \(G=SO(3)\) on \(\mathbb R^3\)
(\(n_\sharp=2\), factor \((2\pi T)^{-1}\)) to confirm the exponent.

## 3. Frozen gauge-quotient orbit volume

For a gauge theory the Bödeker dynamics is \(G\)-equivariant and its noise
kernel is the identity in the \(L^2\) metric on connections (Gate 708).  On
the regular stratum the pushforward of \(e^{-\beta E}\) to the quotient is
\(\operatorname{Vol}(O_A)e^{-\beta E(A)}\) with, by the coarea formula,

\[
 \operatorname{Vol}(O_A)={\operatorname{Vol}(\mathcal G)\over
 \operatorname{Vol}(H_A)}\,\det{}'\bigl(P_{0,A}\bigr)^{1/2},
\]

the Faddeev--Popov density.  Hence the stratum jump \(H_W\to H_\sharp\)
enters as

\[
 \boxed{{\operatorname{Vol}(O_\sharp)\over\operatorname{Vol}(O_W)}
 =\operatorname{Vol}_{L^2}(SO(3)_L)\,
 \Bigl({\operatorname{Det}P_{0\sharp}\over\operatorname{Det}'P_{0W}}\Bigr)^{1/2}
 =8\pi^2\bigl(\operatorname{Vol}\Sigma\bigr)^{3/2}\Bigl({2\over R^2}\Bigr)^{3/2}
 e^{L_s/2}},
\]

with \(\operatorname{Vol}\Sigma=\pi^2R^3/12\), the Gate-701 Gram
\((2/R^2)I_3\) and Gate 710's stable scalar part \(L_s\).  The orbit volume is
therefore fixed by the friction metric; no probability-Haar or other
declared stratum normalization enters the overdamped rate.  This is the
dynamical resolution, conditional on the declared bath, of the
cross-stratum measure left open by Gates 700 and 705 for the Euclidean
amplitude; it does not close `S18-RESLINE` or `S23-RESMEAS` for that
amplitude.

## 4. Frozen assembly

In the reduced theory the Boltzmann weight is \(e^{-\beta E}\) with
\(\beta E=\tfrac1{2g_3^2}\langle a,Pa\rangle_{L^2}\), \(g_3^2=g_L^2T\), so each
Gaussian mode contributes \((2\pi g_3^2/\lambda)^{1/2}\).  The sphaleron
transverse sector has three fewer Gaussian modes than the flat one and one
negative mode treated with \(|\lambda_-|\); the ghost, longitudinal and
\(A_0\) sectors enter through Gate 710.  With
\((\prod_W\lambda/\prod''_\sharp\lambda)^{1/2}=e^{-L_T/2}R^{-4}\) from the
relative zeta value \(-4\), the assembled conditional rate is

\[
 \boxed{\Gamma_{\rm cond}={\lambda_B\over2\pi}\,
 8\pi^2\Bigl({2\operatorname{Vol}\Sigma\over R^2}\Bigr)^{3/2}
 (2\pi g_3^2)^{-3/2}\,|\lambda_-|^{-1/2}R^{-4}\,
 e^{\Delta}\,e^{-\beta B}},
 \qquad
 \Delta=-\tfrac12L_T+\tfrac12L_s+F_{A_0}(m_DR),
\]

and, with \(\lambda_B=3L/(\pi TR^2)\), \(|\lambda_-|=2/R^2\),
\(y=g_L^2TR\), \(L=\log(1/g_L)\),

\[
 \boxed{\Gamma_{\rm cond}R=C\,L\,g_L^2\,y^{-5/2}\,e^{\Delta}\,
 e^{-\pi^2/(8y)}},
 \qquad
 C={12\over\sqrt2}\Bigl({\pi\over12}\Bigr)^{3/2}={\pi^{3/2}\over\sqrt{24}},
 \qquad \Delta\to0.65678\ \ (m_DR\to\infty);
\]

equivalently \(\Gamma_{\rm cond}=C\,L\,g_L^{-3}T^{-5/2}R^{-7/2}e^{\Delta}e^{-\beta B}\).
The certificate must derive the reduction symbolically with exact rational
exponents, verify that \(\Gamma_{\rm cond}\) has mass dimension one, that the
\(\mu\)-exponents \(-4\) (transverse), \(+1\) (thimble) and \(+3\) (orbit)
cancel, and that the static combination of Gate 710 enters once (the
Faddeev--Popov factor sits inside the orbit volume and is not multiplied
again).

## 5. Frozen window, plateau separation and firewalls

In the window \(2\pi/L\ll y\ll1\) with the witness \(g_N=e^{-N}\),
\(y_N=N^{-1/2}\): \(\beta B\to\infty\), \(\sigma_LR\to\infty\) (overdamped
at the barrier), \(m_DR\to\infty\) (\(A_0\) decoupled), \(TR\to\infty\)
(inside the Morse-one window \(\beta<\sqrt2\pi R\)), and
\(\Gamma_{\rm cond}/\lambda_B\to0\) faster than any power, so the
quasi-stationary plateau of Langer's flux exists and the recrossing
correction beyond Langer is subleading in \(1/\beta B\).  Each transition
carries \(\Delta CS=1/24\); \(\Gamma_{\rm cond}\) is the equilibrium
transition rate, with zero net flux (Gate 706).  The formula is conditional
on the declared bath, leading log and one loop; the next-to-leading-log
constant, two-loop static matching and any value of \((g_L,T,R)\) are not
supplied, so no number is predicted.

## 6. Registered exits

- **EXIT A -- programme-derived rate:** the bath and the static measure are
  derived.
- **EXIT R -- conditional compact sphaleron rate:** the Langer--Goldstone
  test passes, the orbit volume is fixed by the friction metric, and the
  assembly is dimensionless and \(\mu\)-independent.  This is the expected
  exit.
- **EXIT N -- prefactor test fails:** the finite-dimensional extrapolation
  does not reach one or the exponent test fails.
- **EXIT O -- assembly obstruction:** a dimension or \(\mu\)-exponent
  mismatch, or a double-counted factor.
- **EXIT X -- integrity or scope failure.**

## 7. Hard kills

- **K1:** use an inertial Kramers or Grote--Hynes prefactor in place of
  \(\lambda_B\).
- **K2:** omit the \((2\pi g_3^2)^{-3/2}\) zero-mode factor or count the
  Faddeev--Popov Jacobian twice.
- **K3:** let the rate depend on \(\mu\).
- **K4:** claim the bath, the NLL constant or a two-loop matching is derived.
- **K5:** quote a numerical rate without declared \((g_L,T,R)\).
- **K6:** use Gate 694's four-dimensional \(\mathcal R_\beta\) or divide
  cover degeneracies by 24.
- **K7:** import Moore's flat-space symmetric-phase coefficient.
- **K8:** claim `S18-RESLINE` or `S23-RESMEAS` closed for the Euclidean
  amplitude.
- **K9:** allow a witness JSON to auto-upgrade this frozen gate.

## 8. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency hashes/payloads,
   including Gate 710's \(L_T\), \(L_s\), zeta values and \(F_{A_0}\) law and
   Gate 709's \(\sigma_L\), \(\lambda_B\);
2. the \(SO(4)\) radial exact test with extrapolation to one, and the
   \(SO(3)\) exponent test;
3. the orbit-volume identity of Section 3 in a finite model: the coarea
   pushforward equals the Faddeev--Popov density;
4. the symbolic assembly, the closed form \(C\), the dimension and the
   \(\mu\)-exponent cancellation;
5. the window limits, plateau separation and Morse-one containment;
6. the absence of the witness and every bath/NLL/two-loop denial;
7. reachable A/R/N/O/X branches with live R derived from evidence;
8. an evidence-derived canonical payload, semantic mutations, exact hashes,
   tail and EOF.

## 9. Primary-source and scope register

- J. S. Langer, Ann. Phys. 54 (1969) 258, DOI
  10.1016/0003-4916(69)90153-5: the multidimensional decay-rate formula with
  the growth rate \(\lambda_+\) of the dissipative dynamics.
- P. Hänggi, P. Talkner and M. Borkovec, Rev. Mod. Phys. 62 (1990) 251, DOI
  10.1103/RevModPhys.62.251: the overdamped (Smoluchowski) limit
  \(\lambda_+=|\lambda_-|/\gamma\) and the mean-first-passage representation;
  structure only.
- P. Arnold and L. McLerran, Phys. Rev. D 36 (1987) 581, DOI
  10.1103/PhysRevD.36.581: the sphaleron-rate prefactor with zero-mode
  \((2\pi T)\) factors and the orbit volume; comparator only, since their
  broken-phase inertial prefactor is not used.
- Gates 694, 700, 701, 706, 708, 709 and 710 as in Section 1.

## 10. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, langer_formula, growth_rate, so4_test_ratios,
so4_extrapolation, so3_test_ratios, so3_extrapolation, orbit_volume_identity,
orbit_volume, stratum_normalization_source, assembly, closed_form,
constant_C, Delta_infinity, mass_dimension, mu_exponents, window_limits,
plateau_separation, morse_one_contained, delta_CS, net_flux,
bath_derived, nll_computed, two_loop_matched, numerical_rate_quoted,
recrossing_plateau_conditional, physical_rate_derived,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT R the proposed new row is `S29-SPHRATECOND [COND]`;
`physical_rate_derived` records the conditional status as false, since the
bath is declared.

## 11. Canon consequence and next admissible gate

If EXIT R survives evaluation, the restricted canon consequence is:

> Conditional on the declared Bödeker bath with the faithful conductivity,
> the compact sphaleron of the Gate-604 benchmark has the overdamped
> Langer--Kramers rate
> \(\Gamma_{\rm cond}R=C\,L\,g_L^2y^{-5/2}e^{\Delta}e^{-\pi^2/(8y)}\),
> \(C=\pi^{3/2}/\sqrt{24}\), \(\Delta\to0.65678\), in the window
> \(2\pi/L\ll y\ll1\); the stratum jump enters as the \(L^2\) orbit volume
> fixed by the friction metric, and the assembly is dimensionless and
> \(\mu\)-independent.  The bath, the next-to-leading-log constant and the
> two-loop static matching remain open.

The next admissible gate must replace the declared bath by the programme's
own compact Schwinger--Keldysh/BV matching, or register the rate in the
predictions ledger as a conditional, parameter-dependent output.

Do not propagate canon in Gate 711's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 12. Evaluation record

### 12.1 Frozen input and dependency adjudication

Evaluated 2026-08-23.  The registered prefix has SHA-256
`b8930c018e13f2e6640a8a993eb10b20031f416c4f4d7126c4595b32ecdff060`.
The executable reads and hashes upstream scripts but never imports or executes them.
Gate 694 is pinned by bytes; the canonical payloads of Gates 700, 701, 706,
708, 709 and 710 are re-parsed with duplicate-key rejection and re-serialized
before their hashes are compared.  The pinned anchors are Gate 700's orbit
dimensions `{A_W: 8, A_sharp: 11}` and reference volume `8*pi^2`, Gate
701's orbit Gram `(2/R^2) I_3` and residual normalization
`Vol_g0(SO(3))/(2*pi*hbar)^(3/2)`, Gate 706's scalar barrier and zero
equilibrium net flux, Gate 708's window, Gate 709's `sigma_L=2*pi*T/(3*L)`
and `lambda_B=3*L/(pi*T*R^2)`, and Gate 710's finite parts
\(L_T=-1.7232\), \(L_s=-0.4096\), relative zeta values \(-4,0,-1,0\) and
\(A_0\) law.

### 12.2 The Langer--Goldstone prefactor against the exact mean first-passage rate

For the \(SO(4)\)-invariant radial potential \(V=\tfrac12r^2-\tfrac14r^4
+\tfrac1{30}r^6\) on \(\mathbb R^4\), with \(r_b=1.17557\),
\(V''(r_b)=-1.23607\), \(V''(0)=1\) and unit friction, the exact mean
first-passage rate is computed from the nested radial integrals at
\(\beta B=24,48,96,192,384\) on \(1.6\times10^5\)-point grids, and the
Langer--Goldstone prediction with \(\operatorname{Vol}(S^3_{r_b})=2\pi^2r_b^3\)
and \((2\pi T)^{-3/2}\) gives
\(\Gamma_{\rm Langer}/\Gamma_{\rm exact}=1.16010,\ 1.07362,\ 1.03542,\
1.01739,\ 1.00862\): monotone, of the form \(1+c/\beta B\) with a stable
\(c\approx3.3\), and the linear extrapolation in \(1/\beta B\) is
\(0.99984\).  The same test with \(G=SO(3)\) on \(\mathbb R^3\), orbit
\(S^2_{r_b}\) and the factor \((2\pi T)^{-1}\), gives
\(1.09473,\ 1.04457,\ 1.02167,\ 1.01069,\ 1.00531\) with extrapolation
\(0.99993\); a wrong exponent \(3/2\) would rescale the ratio by
\((2\pi T)^{-1/2}\) and is excluded.  The finite-dimensional theorem of
Section 2 is therefore the exact asymptotic rate, with the orbit volume and
the \((2\pi T)^{(n_W-n_\sharp)/2}\) zero-mode factor.

### 12.3 The orbit-volume identity

With exact rational arithmetic the script constructs the \(\mathfrak{so}(n)\)
generators, the infinitesimal orbit directions at \((0,\dots,0,r)\) and their
Gram determinant: \(\det{}'=r^4\) with one stabilizer direction for
\(SO(3)\) on \(\mathbb R^3\), and \(r^6\) with three for \(SO(4)\) on
\(\mathbb R^4\).  With \(\operatorname{Vol}(SO(2))=2\pi\),
\(\operatorname{Vol}(SO(3))=8\pi^2\), \(\operatorname{Vol}(SO(4))=16\pi^4\)
for orthonormal generators, the coarea formula
\(\operatorname{Vol}(O_x)=\operatorname{Vol}(G)/\operatorname{Vol}(H_x)\cdot
\det{}'(\mathrm{Gram})^{1/2}\) reproduces \(4\pi r^2\) and \(2\pi^2r^3\)
exactly.  On the gauge quotient this is the Faddeev--Popov density, so the
stratum jump of the compact sphaleron enters the overdamped rate as
\(8\pi^2(\operatorname{Vol}\Sigma)^{3/2}(2/R^2)^{3/2}e^{L_s/2}\), fixed by
the \(L^2\) metric in which the declared Bödeker friction is isotropic.  No
probability-Haar or other declared stratum normalization enters; the
Euclidean amplitude's cross-stratum measure of Gates 700 and 705 is not
thereby closed.

### 12.4 The assembled conditional rate

With exact rational exponents over the symbols \(\pi,2,3,g_L,T,R,L\), the
product of \(\lambda_B/2\pi\), the orbit jump
\(8\pi^2(2\operatorname{Vol}\Sigma/R^2)^{3/2}\), the Gaussian mismatch
\((2\pi g_3^2)^{-3/2}\), the thimble \(|\lambda_-|^{-1/2}\) and the zeta factor
\(R^{-4}\) reduces to \(L\,g_L^{-3}3^{-1/2}2^{-3/2}\pi^{3/2}T^{-5/2}R^{-7/2}\),
and substituting \(T=y/(g_L^2R)\) gives the closed form

\[
 \Gamma_{\rm cond}R=C\,L\,g_L^2\,y^{-5/2}\,e^{\Delta}\,e^{-\pi^2/(8y)},
 \qquad C={\pi^{3/2}\over\sqrt{24}}=1.13663,
\]

with \(C=\pi^{3/2}/\sqrt{24}=(12/\sqrt2)(\pi/12)^{3/2}\) to \(10^{-12}\) and
\(\Delta=-\tfrac12L_T+\tfrac12L_s+F_{A_0}\to0.65680\) as \(m_DR\to\infty\).
The monomial has mass dimension one, and the \(\mu\)-exponents
\(-4\) (transverse), \(+1\) (thimble) and \(+3\) (orbit) cancel exactly; the
Faddeev--Popov factor enters once, inside the orbit volume.

### 12.5 Window, plateau separation and scope

On the balanced witness \(g_N=e^{-N}\), \(y_N=N^{-1/2}\) the extended
asymptotic class with stretched exponentials proves \(\beta B\to\infty\),
\(\sigma_LR\to\infty\), \(m_DR\to\infty\), \(TR\to\infty\),
\(\beta/R\to0\) inside the Morse-one window \(\beta<\sqrt2\pi R\),
\(\Gamma_{\rm cond}R\to0\) and \(\Gamma_{\rm cond}/\lambda_B\to0\) as
\(e^{-\pi^2\sqrt N/8}\) times a power, so the quasi-stationary plateau of
Langer's flux exists and the recrossing correction beyond Langer is
subleading in \(1/\beta B\).  Each transition carries \(\Delta CS=1/24\) and
the equilibrium net flux is zero (Gate 706): zero net flux, with
\(\Gamma_{\rm cond}\) the equilibrium transition rate.  The formula is conditional on the declared bath
at leading log and one loop; the next-to-leading-log constant, two-loop
static matching and the benchmark values of \((g_L,T,R)\) are not supplied,
so no number is quoted.

### 12.6 Source firewall and exit

Langer, DOI 10.1016/0003-4916(69)90153-5, supplies the multidimensional
decay-rate structure with the dissipative growth rate; Hänggi--Talkner--
Borkovec, DOI 10.1103/RevModPhys.62.251, the overdamped limit and the
mean-first-passage representation; Arnold--McLerran, DOI
10.1103/PhysRevD.36.581, the zero-mode \((2\pi T)\) structure as a
comparator only, since no inertial prefactor and no flat-space
symmetric-phase coefficient is used.  The forbidden
`canon/derived_bath_rate_witness.json` is absent.  Gates 706, 708, 709 and
710 record the bath, influence functional, NLL constant, orbit
normalization, prefactor and rate as open, and this gate keeps the bath,
NLL, two-loop, numerical-value, normalization and vacuum fields open;
`S18-RESLINE`, `S23-RESMEAS`, `S3-LOR` and full `S5-BVOPEN` remain open.
The A/R/N/O/X branches are reachable, the live verdict is derived from
computed science and open-bath evidence, and payload, source-state, constant
and hash mutations each regenerate a different valid payload or are
rejected.  The truthful result is therefore

> **EXIT R -- CONDITIONAL COMPACT SPHALERON RATE: LANGER--GOLDSTONE PREFACTOR EXACT, ORBIT VOLUME FIXED BY THE FRICTION METRIC, DIMENSIONLESS AND MU-INDEPENDENT ASSEMBLY; BATH DECLARED, NLL AND TWO-LOOP OPEN.**

The proposed canon consequence is the new row `S29-SPHRATECOND [COND]`;
this evaluation does not propagate it.  A later propagation turn may name
that row in a canon or ledger file only while quoting the common semantic ID
recorded below.

### 12.7 Canonical payload

```json
{"Delta_infinity":"0.65680 (=-L_T/2+L_s/2; F_A0 -> 0)","Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"assembly":"Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)","assembly_valid":true,"bath_derived":false,"closed_form":"Gamma R = C L g^2 y^-5/2 e^Delta exp(-pi^2/(8y)); Gamma = C L g^-3 T^-5/2 R^-7/2 e^Delta exp(-beta B)","constant_C":"pi^(3/2)/sqrt(24) = 1.13663","delta_CS":"1/24 per transition (Gate 694)","derived_facts_sha256":"e6490cc14630b7b49ca1ef4c6bbfb00a98fc91ee20b9747f1ffbe77a9c1f75d6","dimension_valid":true,"exit":"R","exponent_test":true,"gate":711,"growth_rate":"lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)","langer_formula":"Gamma=(lambda_+/2pi)(Vol O_sharp/Vol O_W)(2pi T)^((n_W-n_sharp)/2)(det'H_W/|det''H_sharp|)^(1/2)e^(-beta B)","langer_test":true,"mass_dimension":"1","morse_one_contained":true,"mu_exponents":"transverse -4, thimble +1, orbit +3; total 0","net_flux":"zero in equilibrium (Gate 706); Gamma is the transition rate","new_row":"S29-SPHRATECOND [COND]","nll_computed":false,"numerical_rate_quoted":false,"orbit_identity":true,"orbit_volume":"8 pi^2 (Vol Sigma)^(3/2) (2/R^2)^(3/2) e^(L_s/2), Vol Sigma = pi^2 R^3/12","orbit_volume_identity":"Vol(O_A)=Vol(G)/Vol(H_A) det'(P_0)^(1/2); verified exactly for SO(3) on R^3 and SO(4) on R^4","physical_rate_derived":false,"plateau_separation":"Gamma/lambda_B -> 0 as exp(-pi^2 sqrt(N)/8) on the witness","rate_scope_denials_live":true,"recrossing_plateau_conditional":true,"scope":"conditional overdamped Langer-Kramers compact sphaleron rate at leading log and one loop","selected_vacuum":false,"so3_extrapolation":"0.99993","so3_test_ratios":"betaB=24: 1.09473; betaB=48: 1.04457; betaB=96: 1.02167; betaB=192: 1.01069; betaB=384: 1.00531","so4_extrapolation":"0.99984","so4_test_ratios":"betaB=24: 1.16010; betaB=48: 1.07362; betaB=96: 1.03542; betaB=192: 1.01739; betaB=384: 1.00862","source_denials":true,"stratum_normalization_source":"L^2 friction metric of the declared Bodeker bath; Faddeev-Popov density","two_loop_matched":false,"window_limits":"beta B, sigma R, m_D R, T R -> infinity; beta/R, Gamma R, Gamma/lambda_B -> 0","window_valid":true}
```

### 12.8 Certificate record

- registration-prefix SHA-256: `b8930c018e13f2e6640a8a993eb10b20031f416c4f4d7126c4595b32ecdff060`;
- evaluation-proof SHA-256: `2d8022d199f196fd73ee3042b78d6a924ef29284829537c0f9275ce8418aade1`;
- script SHA-256: `0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c`;
- payload SHA-256: `d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80`;
- common semantic ID: `sc711-d9d29e84a9c747891809`;
- certificate totals: **22/22 computed/static + 11/11 sourced/written assertions**;
- final registered verdict:
  **EXIT R -- CONDITIONAL COMPACT SPHALERON RATE: LANGER--GOLDSTONE PREFACTOR EXACT, ORBIT VOLUME FIXED BY THE FRICTION METRIC, DIMENSIONLESS AND MU-INDEPENDENT ASSEMBLY; BATH DECLARED, NLL AND TWO-LOOP OPEN**.
