# Gate 714: programme-derived compact bath III -- the leading-log collision-rate fixed point on the tower (v94)

## 0. Registered question and expected verdict

After Gates 712 and 713 the Gate-711 rate's bath content is: a derived
fermionic plasma term, a derived gauge pair term (with one open curvature
datum), and the declared hard collision rate \(\gamma_1\).  Gate 714
attacks \(\gamma_1\).  On the compact space the flat leading-log
derivation cannot be copied: the soft transverse spectral function is
pure point at fixed \(R\) (Gates 707/712), so Landau damping exists only
self-consistently, when the collisional width exceeds the \(1/R\)
spacing.  The gate therefore asks three deliberately separate questions.

1. Does the transverse tower reproduce the flat logarithmic phase space
   exactly at large \(K R\) -- i.e. does the discretized log
   \(A(K_1,K_2)=4R^3\sum_{K_1<k\le K_2}d_T/k^3\) converge to
   \(\ln(K_2/K_1)\) with an \(O(1/(K_1R))\) error?
2. Given the sourced flat kernel coefficient \(C_A\alpha T\) per unit
   log (Arnold--Yaffe), does the compact self-consistency map
   \(\Gamma(\hat\gamma)=(C_Ag_L^2T/4\pi)A(\hat\gamma,m_D)\) have a unique
   fixed point, and does it converge on Gate 708's balanced witness to
   the declared leading-log value \(g_L^2TL/2\pi\)?
3. Is the fixed point inside its own validity window -- does
   \(\gamma_1R\to\infty\) hold on the witness with the full six-tier
   hierarchy preserved?

The preregistered expected verdict is

> **EXIT G -- COMPACT LEADING-LOG FIXED POINT DERIVED: THE TOWER LOG IS EXACT TO O(1/(K R)); THE SELF-CONSISTENCY MAP HAS A UNIQUE FIXED POINT CONVERGING TO GAMMA_1 = C_A ALPHA T L = G^2 T L/(2 PI) ON THE WITNESS; THE WINDOW IS SELF-CONSISTENT; THE KERNEL COEFFICIENT REMAINS SOURCED.**

This turns Gate 708's declared \(\gamma_1\) into the unique fixed point
of a compact self-consistency map whose logarithmic phase space is
derived from the programme's own tower; the flat kernel **coefficient**
(the hard-scattering matrix element per unit log) remains sourced, and
the smeared-tower derivation of the Landau density itself -- the full
Schwinger--Keldysh matching -- remains open.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 707, 708, 709, 711, 712 and 713.  The
load-bearing roles are:

- Gate 707: the transverse census behind \(d_T(n,\sigma)\) and the
  \(\Lambda=n^2+\sigma^2-3\) tower;
- Gate 708: the declared bath, the sourced Arnold--Yaffe kernel
  (arXiv:hep-ph/9912305, Eqs. (4)--(13)), the balanced witness
  `g_N=exp(-1*N), L_N=N, y_N=N^-1/2`, the window `2*pi/L << y << 1` and
  the declared `gamma1_LL` = `g^2*T*L/(2*pi)`;
- Gate 709: the faithful \(m_D^2({\rm SU(2)_L})=g_L^2T^2\), the faithful
  `sigma_L` = `2*pi*T/(3*L)` and `lambda_B` = `3*L/(pi*T*R^2)`;
- Gate 711: the conditional rate consuming \(\gamma_1\);
- Gate 712: the Drude split `sigma_L = omega_pl^2/gamma_1`;
- Gate 713: the derived numerator
  `omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9`
  with the \(\sigma=0\) curvature status
  `unregistered; the single open datum of the plasma total`.

Exactly one Gate-714 note and one `714_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/leading_log_kernel_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen sourced kernel

The flat leading-log damping kernel is sourced, not derived: between the
infrared cutoff \(\mu\) and the Debye scale \(m_D\), soft transverse
exchange deposits

\[
 d\Gamma={C_A\,g_L^2T\over4\pi}\,d\ln k ,\qquad C_A=2,
\]

so \(\gamma(\mu)\simeq C_A\alpha T\ln(m_D/\mu)\) (Arnold--Yaffe,
arXiv:hep-ph/9912305, Eqs. (4)--(13); already pinned by Gate 708).  The
faithful Debye scale is \(m_D=g_LT\) (Gate 709).  The compact gate
replaces only the phase-space measure \(d\ln k\) by the exact tower sum;
the coefficient \(C_A g_L^2T/4\pi=g_L^2T/2\pi\) per unit log carries the
hard matrix element and stays a sourced input at this gate.

## 3. Frozen discretized log

With the transverse census \(d_T(n,\sigma)\) on \(\Lambda=n^2+\sigma^2-3>0\)
and \(k=\sqrt\Lambda/R\), the tower's logarithmic phase-space functional
is

\[
 A(K_1,K_2)={\pi^2\over3\,{\rm Vol}\,\Sigma}\sum_{K_1<k\le K_2}{d_T\over k^3}
 =4R^3\!\!\sum_{K_1<k\le K_2}{d_T\over k^3},
 \qquad {\rm Vol}\,\Sigma={\pi^2R^3\over12},
\]

normalized so that the Weyl density \(N(K)=K^3R^3/12\) (six transverse
components) gives \(A\to\ln(K_2/K_1)\).  The frozen requirements: the
prefactor identity \(\pi^2/(3\,{\rm Vol}\,\Sigma)=4/R^3\) exact; exact
additivity \(A(K_1,K_2)+A(K_2,K_3)=A(K_1,K_3)\); and convergence

\[
 \bigl|A(K_1,K_2)-\ln(K_2/K_1)\bigr|\le{0.7\over K_1R}
\]

on windows with \(K_1R\in\{20,30,40,80\}\) and
\(K_2/K_1\in\{e,4,e^2,10\}\), with the \(K_1R=80\) deviation strictly
smaller than the \(K_1R=20\) deviation on the common ratio \(e\).

## 4. Frozen self-consistency map and witness fixed point

The compact self-consistency map is
\(\Gamma(\hat\gamma)=(g_L^2T/2\pi)A(\hat\gamma,m_D)\): the trial width
\(\hat\gamma\) acts as the infrared endpoint of the derived tower log,
and a fixed point \(\gamma_1=\Gamma(\gamma_1)\) is a self-consistent
collisional width.  Frozen structure:

- **Uniqueness.** \(A(\hat\gamma,m_D)\) is nonincreasing in
  \(\hat\gamma\) (constant across the empty region below the first bath
  mode \(k=\sqrt{26}/R\), strictly decreasing across every
  mode-containing window), so
  \(h(\hat\gamma)=\hat\gamma-\Gamma(\hat\gamma)\) is strictly increasing
  and the fixed point is unique on \((0,m_D)\).
- **Compact vs continuum.** In the demonstration units \(R=1\),
  \(g_L^2T=2\pi\), the compact fixed points at \(m_D=100,400,1600\) must
  agree with the continuum fixed points of
  \(\hat\gamma=\ln(m_D/\hat\gamma)\) within \(0.40\), \(0.12\) and
  \(0.10\) respectively, strictly decreasing; the largest gap is the
  honest imprint of the empty tower region below \(k=\sqrt{26}/R\) on a
  fixed point that still sits near it, and it dies away as the fixed
  point grows.
- **Witness asymptotics.** On Gate 708's balanced witness
  (\(g=e^{-N}\), \(L=N\), \(y=N^{-1/2}\), \(m_D=g_LT\)) the continuum
  fixed point in the exact log variable \(u=\ln(m_D/\gamma_1)\) solves

\[
 u=N+\ln(2\pi)-\ln u ,
\]

  a strictly monotone equation with a unique root; iterating it in pure
  log arithmetic (no overflowing exponentials) must give
  \(\gamma_1/(g_L^2TL/2\pi)=u/N\to1\) over
  \(N\in\{10,10^2,10^3,10^4,10^5\}\), with residual below \(10^{-12}\)
  and \(|u/N-1|\) decreasing like \(\ln N/N\).
- **Window self-consistency.** In exact log-space, on the witness the
  six-tier hierarchy of Gate 708 must hold with all gaps diverging once
  the fixed point clears the tower spacing (\(\gamma_1R>1\), reached by
  \(N=160\) on the witness):

\[
 TR\gg m_DR\gg\gamma_1R\gg\mu_RR\gg1\gg\lambda_BR,
 \qquad
 \gamma_1R={y\,u\over2\pi}\sim{\sqrt N\over2\pi}\to\infty ,
\]

  with \(\mu_R=\sqrt{\gamma_1/R}\) and Gate 709's
  \(\lambda_B=3L/(\pi TR^2)\).  \(\gamma_1R\to\infty\) is precisely the
  self-smearing criterion: the collisional width exceeds the \(1/R\)
  tower spacing, so treating the soft spectral function as continuous is
  consistent at the fixed point (its first-principles smeared-tower
  derivation stays open).
- **Assembly.** \(\sigma_L=m_D^2/(3\gamma_1)=2\pi T/(3u)\to2\pi T/(3L)\),
  reproducing Gate 709's faithful conductivity at leading log; with Gate
  713, both the numerator and \(\gamma_1\) of the Drude split
  \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\) are now constrained by the
  programme.

## 5. Frozen bath ledger after Gates 712--714

Derived from the programme's data: the fermionic plasma term
(\(\pi^2RT^2/36\)), the gauge pair term (\(\pi^2RT^2/36\)), the exactly
linear homogeneous and \(\sigma=\pm2\) flows, the tower's logarithmic
phase space, the uniqueness and leading-log value of the collision fixed
point, and the window's self-consistency.  Sourced: the flat kernel
coefficient \(C_A\alpha T\) per unit log.  Open: the \(\sigma=0\)
curvature sum (Gate 713's datum), the NLL constant, and the full compact
Schwinger--Keldysh/BV influence functional.  The Gate-711 rate remains
conditional; no numerical rate is quoted.

## 6. What the result does and does not close

Gate 714 positively establishes: the exact tower log with its error law;
the unique compact fixed point; the leading-log identification
\(\gamma_1=C_A\alpha TL(1+O(\ln L/L))=g_L^2TL/2\pi\); the self-smearing
criterion \(\gamma_1R\to\infty\); and the leading-log reproduction of the
faithful \(\sigma_L\).

It does not establish: the kernel coefficient (sourced); the NLL
constant; the smeared-tower Landau density or any Schwinger--Keldysh
matching; the \(\sigma=0\) curvature; a rate correction or numerical
rate; any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`,
`S5-BVOPEN`.

## 7. Registered exits

- **EXIT A -- kernel also derived:** the coefficient per unit log is
  derived from the programme's data.
- **EXIT G -- compact leading-log fixed point derived:** the expected
  exit above.
- **EXIT N -- fixed-point mismatch:** the tower log or the fixed point
  fails to converge to the declared leading-log value.
- **EXIT O -- structural obstruction:** the prefactor identity,
  additivity, uniqueness or window hierarchy fails.
- **EXIT X -- integrity or scope failure.**

## 8. Hard kills

- **K1:** use the pure-gauge \(m_D^2=(2/3)g_L^2T^2\) in place of the
  faithful \(m_D^2=g_L^2T^2\), or mix the two.
- **K2:** claim the kernel coefficient, the NLL constant or the
  smeared-tower Landau density is derived.
- **K3:** treat \(A\) as exactly \(\ln\) (ignore the discretization
  error) or drop the error law.
- **K4:** evaluate the witness with overflowing raw exponentials instead
  of exact log variables.
- **K5:** adjudicate Gate 713's \(\sigma=0\) curvature or apply a rate
  correction.
- **K6:** use cover degeneracies, include \(\Lambda\le0\) labels, or
  include the system modes in the phase space.
- **K7:** allow a witness JSON to auto-upgrade this frozen gate.
- **K8:** quote a numerical physical rate.

## 9. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including the Gate-708 witness and kernel-citation strings
   and Gate-713's numerator and curvature-status strings;
2. the census rederivation with the system modes excluded and the Weyl
   density \(K^3R^3/12\);
3. the exact prefactor identity \(\pi^2/(3{\rm Vol}\Sigma)=4/R^3\);
4. exact additivity of \(A\) and the error law on the registered
   windows;
5. monotonicity of \(A\) in its lower endpoint and uniqueness of the
   fixed point on a bracket;
6. the compact-vs-continuum fixed-point comparison at
   \(m_D=100,400,1600\);
7. the witness fixed point in exact log variables over five decades of
   \(N\), with residual, monotonicity and \(\ln N/N\) scaling;
8. the six-tier log-space hierarchy with diverging gaps and
   \(\gamma_1R\to\infty\);
9. the leading-log \(\sigma_L=2\pi T/(3u)\) reproduction of Gate 709;
10. the bath-ledger bookkeeping (derived/sourced/open) and every scope
    denial;
11. reachable A/G/N/O/X branches with live G derived from evidence, an
    evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 10. Primary-source and scope register

- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13): the
  leading-log collision kernel \(C_A\alpha T\ln(m_D/\mu)\); sourced
  coefficient, derived compact phase space.
- D. Bödeker's effective theory as quoted through Gate 708's registered
  boundary; no new external source is admitted for the coefficient.
- Gates 707/709/711/712/713: internal, as pinned.

## 11. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, kernel_source, kernel_coefficient_derived,
phase_space_functional, prefactor_identity, additivity_exact,
log_error_law, log_windows, fixed_point_unique, compact_vs_continuum,
witness_equation, witness_ratios, witness_residual, gamma1_LL,
gamma1R_divergence, self_smearing_criterion, hierarchy_tiers,
sigma_L_leading_log, drude_status, bath_ledger, sigma0_curvature_status,
nll_computed, influence_functional_derived, landau_density_derived,
physical_rate_derived, rate_correction_applied, numerical_rate_quoted,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT G the proposed new row is `S32-GAMMALOG [COND]`, with the
kernel coefficient, NLL constant, Landau density, curvature and rate
fields open.

## 12. Canon consequence and next admissible gate

If EXIT G survives evaluation, the restricted canon consequence is:

> The hard collision rate of the compact sphaleron bath is no longer a
> bare declaration: the tower's logarithmic phase space is derived
> (exact to \(O(1/(KR))\)), the compact self-consistency map built on
> the sourced Arnold--Yaffe coefficient has a unique fixed point, and on
> the balanced witness it converges to \(\gamma_1=g_L^2TL/2\pi\) inside
> a self-consistent window with \(\gamma_1R\to\infty\); the faithful
> \(\sigma_L=2\pi T/(3L)\) follows at leading log.  The kernel
> coefficient stays sourced; the \(\sigma=0\) curvature, the NLL
> constant and the Schwinger--Keldysh matching stay open.

The next admissible gates are the \(\sigma=0\) curvature computation
from Gate 707's compressed second-order blocks, and the smeared-tower
Landau-density construction (the first Schwinger--Keldysh matching
step).

Do not propagate canon in Gate 714's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 13. Evaluation record

Registration frozen 2026-08-25 (the compact-vs-continuum bounds and the
\(N\ge160\) hierarchy onset were sharpened against the first prototype
before freezing).  The registration prefix (everything above this section)
has SHA-256
`46a0bf88273a4f778514062b9811fd4817c02bcf93906a64cbd78cb756fea0db`,
pinned inside `scripts/714_compact_leading_log_collision_fixed_point.py`,
which pins the note and script bytes, and the unique canonical payloads,
of Gates 707, 708, 709, 711, 712 and 713.

### 13.1 Registered upstream data

The sourced kernel is quoted through Gate 708's pinned citation
`P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)`, with the
balanced witness `g_N=exp(-1*N), L_N=N, y_N=N^-1/2`, the window
`2*pi/L << y << 1` and the declared collision rate `g^2*T*L/(2*pi)`
common to Gates 708 and 709.  Gate 709 supplies the faithful Debye value
`g^2*T^2`, the conductivity `2*pi*T/(3*L)` and the growth
`3*L/(pi*T*R^2)`; Gate 711 holds `lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)`
with no physical rate; Gate 712 supplies the Drude split
`sigma_L = omega_pl^2/gamma_1`; Gate 713 supplies the derived numerator
`omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9`
with the sigma=0 curvature status carried verbatim as
`unregistered; the single open datum of the plasma total`.  Gate 707's
census pin is unchanged: the system modes are the (1,0) reaction and the
`five Gate706 shapes` at (3,2), both excluded from the phase space.

### 13.2 Tower phase space

The census rederivation (system modes excluded) matches the Weyl density
\(K^3/12\) with cumulative ratios 1.0209, 1.0128, 1.0060 at
\(KR=40,80,160\); the prefactor identity
\(\pi^2/(3{\rm Vol}\Sigma)=4/R^3\) is exact rational arithmetic;
additivity \(A(20,40)+A(40,80)=A(20,80)\) holds to \(10^{-12}\).  On all
six registered windows the tower log matches \(\ln(K_2/K_1)\) within the
error law \(0.7/(K_1R)\):

> dev(20,e) = -0.02305, dev(30,4) = -0.00537, dev(40,e) = -0.01233,
> dev(40,e^2) = -0.00807, dev(40,10) = -0.00759, dev(80,e) = -0.00360,

with the \(K_1R=80\) deviation strictly below the \(K_1R=20\) one.

### 13.3 Fixed point

\(A(\hat\gamma,m_D)\) is nonincreasing, exactly flat below the first
bath mode \(k=\sqrt{26}\) and strictly decreasing across every
mode-containing window, so \(h(\hat\gamma)=\hat\gamma-A\) is strictly
increasing with exactly one sign change: the fixed point is unique
(\(\gamma_*(400)=4.4124\), self-consistent to \(10^{-6}\)).  Against the
continuum fixed points of \(\hat\gamma=\ln(m_D/\hat\gamma)\) the gaps
are 0.3570, 0.0773, 0.0608 at \(m_D=100,400,1600\) -- inside the
registered bounds 0.40/0.12/0.10 and strictly decreasing, the largest
being the honest imprint of the empty tower region below \(\sqrt{26}/R\).

### 13.4 Witness limit

In exact log variables the witness equation \(u=N+\ln(2\pi)-\ln u\) is
solved with residual below \(10^{-12}\) at
\(N=10,10^2,10^3,10^4,10^5\), giving
\(\gamma_1/(g_L^2TL/2\pi)=u/N\) = 0.95784, 0.97260, 0.99494, 0.99926,
0.99990 -- monotone above \(N=10^2\) with the \(\ln N/N\) law -- and at
finite witness points \(N=10..320\): 0.95784, 0.94494, 0.95488,
0.96860, 0.97989, 0.98776 (monotone above \(N=20\)).  The declared
`g^2*T*L/(2*pi)` is therefore the unique fixed point at leading log.

### 13.5 Window and conductivity

\(\gamma_1R=yu/2\pi\) = 0.482, 0.961, 1.973, 3.997, 8.034 at
\(N=10,40,160,640,2560\): the self-smearing criterion
\(\gamma_1R\to\infty\) holds, and for \(N\ge160\) the six-tier log-space
hierarchy \(TR\gg m_DR\gg\gamma_1R\gg\mu_RR\gg1\gg\lambda_BR\) holds
with every gap growing.  The leading-log conductivity
\(\sigma_L=2\pi T/(3u)\) reproduces the faithful `2*pi*T/(3*L)` with
\(L/u\) = 1.04402, 1.02817, 1.00074 at \(N=10,10^2,10^4\).

### 13.6 Bath ledger

Derived: the fermionic and gauge-pair plasma terms, the tower log with
its error law, the unique fixed point and its leading-log value, the
window's self-consistency.  Sourced: the kernel coefficient
\(C_A\alpha T\) per unit log.  Open: the \(\sigma=0\) curvature, the NLL
constant, the smeared-tower Landau density and the Schwinger--Keldysh
matching.  No scenario is adjudicated and no numerical rate is quoted.

### 13.7 Verdict

All twenty-three computed/static checks and ten sourced/written
assertions pass.  The evidence state selects

> **EXIT G -- COMPACT LEADING-LOG FIXED POINT DERIVED: THE TOWER LOG IS EXACT TO O(1/(K R)); THE SELF-CONSISTENCY MAP HAS A UNIQUE FIXED POINT CONVERGING TO GAMMA_1 = C_A ALPHA T L = G^2 T L/(2 PI) ON THE WITNESS; THE WINDOW IS SELF-CONSISTENT; THE KERNEL COEFFICIENT REMAINS SOURCED.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"additivity_exact":true,"bath_ledger":"derived: fermionic and gauge-pair plasma terms, tower log, fixed point, window; sourced: C_A alpha T per unit log; open: sigma=0 curvature, NLL, SK matching","compact_vs_continuum":"m_D=100: gap 0.3570; m_D=400: gap 0.0773; m_D=1600: gap 0.0608","drude_status":"sigma_L = omega_pl^2/gamma_1 with numerator constrained by Gates 712/713 and gamma_1 by this fixed point","exit":"G","fixed_point_unique":"h(gamma)=gamma-(g^2 T/2 pi)A strictly increasing, one sign change on (0,m_D)","gamma1R_divergence":"gamma_1 R = y u/(2 pi) ~ sqrt(N)/(2 pi) -> infinity","gamma1_LL":"g^2*T*L/(2*pi): the declared value is the unique fixed point at leading log, u/N -> 1","gate":714,"hierarchy_tiers":"TR >> m_D R >> gamma_1 R >> mu_R R >> 1 >> lambda_B R, all gaps diverging on the witness once gamma_1 R > 1 (N >= 160)","influence_functional_derived":false,"kernel_coefficient_derived":false,"kernel_source":"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13): dGamma = C_A g^2 T/(4 pi) dln k, C_A=2, m_D=g T faithful","landau_density_derived":false,"log_error_law":"|A - ln(K2/K1)| <= 0.7/(K1 R) on all six registered windows; dev(80,e) < dev(20,e)","log_windows":"K1 R in {20,30,40,80}, K2/K1 in {e,4,e^2,10}","new_row":"S32-GAMMALOG [COND]","nll_computed":false,"numerical_rate_quoted":false,"phase_space_functional":"A(K1,K2)=4 R^3 sum_{K1<k<=K2} d_T/k^3 over the non-system transverse tower","physical_rate_derived":false,"prefactor_identity":"pi^2/(3 Vol Sigma)=4/R^3 with Vol Sigma=pi^2 R^3/12, exact","rate_correction_applied":false,"scope":"compact leading-log collision-rate fixed point on the transverse tower; sourced kernel coefficient; derived phase space, uniqueness, witness limit and window","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","self_smearing_criterion":"collisional width exceeds the 1/R tower spacing at the fixed point; smeared-tower Landau density not derived","sigma0_curvature_status":"unregistered; carried open from Gate 713 without adjudication","sigma_L_leading_log":"sigma_L = m_D^2/(3 gamma_1) = 2 pi T/(3 u) -> 2*pi*T/(3*L), the faithful Gate-709 value","witness_equation":"u = N + ln(2 pi) - ln u, exact log variables, unique root","witness_ratios":"N=10: 0.95784; N=100: 0.97260; N=1000: 0.99494; N=10000: 0.99926; N=100000: 0.99990","witness_residual":"< 1e-12 at all five decades"}
```

### 13.8 Certificate record

- registration-prefix SHA-256: `46a0bf88273a4f778514062b9811fd4817c02bcf93906a64cbd78cb756fea0db`;
- evaluation-proof SHA-256: `d8ca2c28b73c20bb62533a661398f00ea6ee10b3610a328b0e8d93ee20457013`;
- script SHA-256: `3413edf38a9e66bc6e953a3862ef2a4c866c54afc3360b9a73b0252ff771786a`;
- payload SHA-256: `c18a81f013cfd257d08cd5956989c995137fcede57f6135b33f824465ec94844`;
- common semantic ID: `sc714-c18a81f013cfd257d08c`;
- certificate totals: **23/23 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **EXIT G -- COMPACT LEADING-LOG FIXED POINT DERIVED: THE TOWER LOG IS EXACT TO O(1/(K R)); THE SELF-CONSISTENCY MAP HAS A UNIQUE FIXED POINT CONVERGING TO GAMMA_1 = C_A ALPHA T L = G^2 T L/(2 PI) ON THE WITNESS; THE WINDOW IS SELF-CONSISTENT; THE KERNEL COEFFICIENT REMAINS SOURCED**.
