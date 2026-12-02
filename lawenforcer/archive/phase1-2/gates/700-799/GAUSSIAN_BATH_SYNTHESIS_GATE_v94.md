# Gate 722: programme-derived compact bath X -- the Gaussian influence functional synthesis (v94)

## 0. Registered question and expected verdict

Gates 708--721 derived, one number at a time, the compact sphaleron
bath: the plasma numerator \(\omega_{\rm pl}^2=5g_L^2T^2/9\) (Gate
715), the collision fixed point \(\gamma_1=g^2TL/2\pi\) (Gate 714),
the conductivity \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\), the friction
eigenvalue \(\lambda_B\) and the reassembled rate constant
\(C'=(3/5)C\) (Gate 717), the exact vertex profiles (Gates 718--719),
deck-exactness (Gate 720) and the NLL band (Gate 721).  Gate 722 asks
the synthesis question: **is this list the output of a single Gaussian
influence functional** -- the Drude kernel

\[
 \boxed{\sigma(\omega)={\omega_{\rm pl}^2\over\gamma_1-i\omega}
 =\sigma_L\,{\gamma_1\over\gamma_1-i\omega}} ,
\]

with classical noise \(S(\omega)=2T\,{\rm Re}\,\sigma(\omega)\) --
carrying **no third parameter**, obeying the exact fluctuation--
dissipation, causality, passivity and sum-rule identities, and
reproducing every derived bath output above?

The preregistered expected verdict is

> **EXIT G -- GAUSSIAN BATH SYNTHESIZED: ONE DRUDE KERNEL, FULLY SPECIFIED BY THE TWO DERIVED NUMBERS (OMEGA_PL^2, GAMMA_1) AND THE TEMPERATURE, SATISFIES THE CLASSICAL FDT, IS CAUSAL AND PASSIVE, SATURATES THE DRUDE SUM RULE AT EXACTLY THE DERIVED PLASMA WEIGHT, AND REPRODUCES EVERY DERIVED BATH OUTPUT OF GATES 708--721; THE BATH'S SOURCED CONTENT REMAINS THE FLAT COLLISION COEFFICIENT PER UNIT LOG AND THE NLL CONSTANT C_1'S BAND; NON-GAUSSIAN CORRECTIONS STAY OPEN.**

No physical rate is quoted; no non-Gaussian matching is claimed.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload, for Gates 708, 711, 714, 715, 717, 720 and 721:
Gate 708's Arnold--Yaffe pin and balanced witness; Gate 711's rate
assembly; Gate 714's fixed point; Gate 715's numerator and gauge
total; Gate 717's \(\sigma_L\), \(\lambda_B\), reassembly and scaling
theorem; Gate 720's deck bound; Gate 721's band transmission.

Exactly one Gate-722 note and one `722_*.py` executable may exist.
The executable must read and hash, but never import or execute,
upstream scripts.  No `canon/gaussian_bath_witness.json` may be
present; its appearance makes this certificate EXIT X.

## 2. Frozen kernel identity battery

All kernel identities are exact rational-function identities, checked
in exact `Fraction` complex arithmetic at the two generic benchmarks
\((\gamma_1,\omega_{\rm pl}^2)=(3/2,\,5/4)\) and \((7/5,\,11/8)\) with
\(T=7/3\), on the frequency grid
\(\omega\in\{0,\,1/7,\,-3/2,\,5,\,-22/3,\,100\}\):

- **algebra:** \((\gamma_1-i\omega)\,\sigma(\omega)=\omega_{\rm pl}^2\);
  \({\rm Re}\,\sigma=\omega_{\rm pl}^2\gamma_1/(\gamma_1^2+\omega^2)\),
  \({\rm Im}\,\sigma=\omega_{\rm pl}^2\omega/(\gamma_1^2+\omega^2)\);
  \(\sigma(0)=\sigma_L=\omega_{\rm pl}^2/\gamma_1\);
  \(\sigma(-\omega)=\overline{\sigma(\omega)}\); all exact;
- **limits:** the overdamped and inertial deviations obey the exact
  laws \(|\sigma-\sigma_L|^2/\sigma_L^2=s^2/(1+s^2)\) at
  \(s=\omega/\gamma_1=4^{-k}\) and
  \(|-i\omega\sigma-\omega_{\rm pl}^2|^2/\omega_{\rm pl}^4=1/(1+s^2)\)
  at \(s=4^k\), \(k=1..6\) -- verified as exact rational identities --
  hence are strictly decreasing with final squared values
  \(\le10^{-7}\);
- **classical FDT:** \(S(\omega)=2T\,{\rm Re}\,\sigma(\omega)>0\) and
  even, and the fluctuation--dissipation ratio
  \(S(\omega)/(2\,{\rm Re}\,\sigma(\omega))=T\) is
  \(\omega\)-independent, exactly: one temperature and one kernel
  generate both noise and friction;
- **time domain:** the friction kernel
  \(\eta(t)=\sigma_L\gamma_1e^{-\gamma_1t}\theta(t)\) reproduces
  \(\sigma(\omega)\) as its Laplace transform: Simpson quadrature with
  \(2^{14}\) intervals on \([0,60/\gamma_1]\) matches both components
  within \(10^{-8}\) on a six-point \(\omega\) grid, and
  \(\int_0^\infty\eta\,dt=\sigma_L\) within \(10^{-10}\);
- **causality and passivity:** the unique pole sits at
  \(\omega=-i\gamma_1\), strictly in the lower half plane
  (\(\gamma_1>0\) by Gate 714); \({\rm Re}\,\sigma(x+iy)>0\) exactly on
  the rational grid \(x\in\{-5,-1/3,0,2,40\}\),
  \(y\in\{0,1/9,3,50\}\) (positive-real/passive); the closed contour
  integral over the upper-half-plane rectangle
  \([-5\gamma_1,5\gamma_1]\times[\gamma_1/10,4\gamma_1]\) (Simpson,
  \(2^{12}\) per side) vanishes within
  \(10^{-9}\,\sigma_L\gamma_1\);
- **Drude sum rule:** the substituted integrand identity
  \({\rm Re}\,\sigma(\gamma_1s)\cdot\gamma_1(1+s^2)=\omega_{\rm pl}^2\)
  holds exactly at \(s\in\{0,1/2,-3,22/7,100\}\); the antiderivative
  certificate \(d/d\omega\,\arctan(\omega/\gamma_1)
  =\gamma_1/(\gamma_1^2+\omega^2)\) holds by Richardson central
  differences within \(10^{-9}\); direct Simpson (\(2^{15}\) intervals
  on \([-100\gamma_1,100\gamma_1]\)) plus the arctan tail gives
  \(\int(d\omega/\pi)\,{\rm Re}\,\sigma=\omega_{\rm pl}^2\) within
  \(10^{-6}\) relative -- the sum rule saturates at exactly the
  derived plasma weight, \(\sigma_L\gamma_1=\omega_{\rm pl}^2\) as an
  exact monomial identity.

## 3. Frozen reproduction table

In exact monomial algebra over \((\pi,g,T,L,R)\) with `Fraction`
coefficients:

- \(\omega_{\rm pl}^2=(5/9)g^2T^2\) (Gate 715),
  \(\gamma_1=(1/2\pi)g^2TL\) (Gate 714);
- \(\sigma_L=\omega_{\rm pl}^2/\gamma_1=(10/9)\pi T/L\), exactly
  \(5/3\) times Gate 709's \(2\pi T/3L\);
- \(\lambda_B=|\lambda_-|/\sigma_L=(9/5)L/(\pi TR^2)\) with
  \(|\lambda_-|=2/R^2\), exactly \(3/5\) times Gate 709's
  \(3L/(\pi TR^2)\);
- \(M_h=\pi^2R/(4g^2)\) from Gate 715's gauge total
  \(M_h\cdot4g_L^2T^2/9=\pi^2RT^2/9\); the homogeneous susceptibility
  \(M_h\omega_{\rm pl}^2=(5/36)\pi^2RT^2
  =\chi_f+\chi_{\rm pair}+\chi_{\rm sea}\) with the exact
  \((1+1+3)/36\) split;
- the rate constant: \(C'^2=3\pi^3/200\) and \(C^2=\pi^3/24\), so
  \(C'^2/C^2=9/25\) -- Gate 717's \(C'=(3/5)C\) as an exact monomial
  square identity -- with Gate 717's reassembled powers
  \(L^1g^2y^{-5/2}\) pinned from its payload.

## 4. What the result does and does not close

Gate 722 positively establishes: one Gaussian (Drude) functional,
fully specified by the two derived numbers and the temperature, owns
every derived bath output; the exact FDT/causality/passivity/sum-rule
battery; the precise statement that the bath's remaining sourced
content is the flat AY coefficient per unit log plus \(c_1\)'s band.

It does not establish: any non-Gaussian or Schwinger--Keldysh matching
beyond the Gaussian order; the value of \(c_1\) or its compact
correction; any physical rate; any change to `S18-RESLINE`,
`S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 5. Registered exits

- **EXIT G -- Gaussian bath synthesized:** the expected exit above.
- **EXIT N -- identity failure:** an FDT, sum-rule, time-domain or
  reproduction identity fails.
- **EXIT O -- structural obstruction:** causality or passivity fails.
- **EXIT X -- integrity or scope failure.**

## 6. Hard kills

- **K1:** quote a physical rate or apply the bath to any physical
  prediction row.
- **K2:** claim non-Gaussian or beyond-Gaussian Schwinger--Keldysh
  matching.
- **K3:** introduce any kernel parameter beyond
  \((\omega_{\rm pl}^2,\gamma_1,T)\) -- a third fitted number is
  prohibited.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 7. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the seven dependency pins with
their payload needles; the exact kernel algebra, limits and FDT at
both benchmarks; the time-domain quadratures; the causality, passivity
and contour checks; the sum-rule battery; the monomial reproduction
table; the status bookkeeping; the attribution-conditional
`S40-BATHSYNTH` scan; reachable G/N/O/X branches; the canonical
payload, mutations, hashes, tail and EOF.

## 8. Primary-source and scope register

- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, through Gate 708's
  pin: the flat collision coefficient per unit log and the NLL
  constant, both sourced, neither asserted.
- Gates 711/714/715/717/720/721: internal.

## 9. Canonical payload contract and canon consequence

The unique canonical JSON object must record at least:

```text
gate, exit, scope, kernel, kernel_dc, kernel_inertial, fdt_classical,
noise_positivity, causality_pole, passivity, kk_contour, sum_rule,
time_domain, reproduction_sigma_L, reproduction_lambda_B,
reproduction_ratio_709, reproduction_numerator_split,
reproduction_rate_constant, gaussian_content, sourced_content,
non_gaussian_status, influence_functional_derived,
nll_value_asserted, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT G the proposed new row is `S40-BATHSYNTH [COND]`, with
`influence_functional_derived` true at Gaussian order only and the
non-Gaussian, \(c_1\)-value and physical-rate fields open.

If EXIT G survives evaluation, the restricted canon consequence is:

> The compact sphaleron bath programme closes at Gaussian order: a
> single Drude influence functional, fixed by the two derived numbers
> \((\omega_{\rm pl}^2,\gamma_1)\) and the temperature, is causal,
> passive, obeys the classical FDT, saturates its sum rule at the
> derived plasma weight, and reproduces every output of Gates
> 708--721.  The bath's sourced content is exactly the flat
> Arnold--Yaffe collision coefficient per unit log and the NLL
> constant \(c_1\), whose band is Gate 721's single factor.  Open:
> non-Gaussian corrections, the compact \(c_1\) correction, the
> cosmological embedding.

The next admissible gates are the compact NLL correction and the
cosmological embedding.

Do not propagate canon in Gate 722's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-25 (the limits bullet was sharpened against
the first exact run from a loose decimal bound to the exact rational
laws \(s^2/(1+s^2)\) and \(1/(1+s^2)\) before sealing).  The
registration prefix has SHA-256
`9b394324ceac1c2e43a33b824b9f1b934b1866ae6726f116591c3ec205137854`,
pinned inside `scripts/722_gaussian_bath_synthesis.py`, which pins the
note and script bytes, and the unique canonical payloads, of Gates
708, 711, 714, 715, 717, 720 and 721.

### 10.1 Registered upstream data

Gate 708 pins `Eqs. (4)--(13) and (26)--(27)` of Arnold--Yaffe and the
balanced witness `g_N=exp(-1*N), L_N=N, y_N=N^-1/2`.  Gate 714
supplies the fixed point `g^2*T*L/(2*pi)`; Gate 715 the numerator
`omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3`
and the gauge total fixing \(M_h\); Gate 717 the scaling theorem
(`sigma_L enters Gate 711's assembly only through lambda_B`) with the
derived \(\sigma_L\), \(\lambda_B\) and reassembled constant; Gate 720
the deck bound; Gate 721 the band transmission
(`c1 enters only gamma_1's logarithm`).

### 10.2 Kernel battery

At both generic benchmarks, in exact rational arithmetic: the algebra
\((\gamma_1-i\omega)\sigma=\omega_{\rm pl}^2\) with the closed Re/Im
forms, \(\sigma(0)=\sigma_L\), reality, and the exact limit laws; the
classical FDT with \(\omega\)-independent temperature ratio; the
time-domain kernel \(\eta(t)=\sigma_L\gamma_1e^{-\gamma_1t}\theta(t)\)
reproducing \(\sigma(\omega)\) within \(10^{-8}\) and \(\sigma_L\)
within \(10^{-10}\); the pole strictly in the lower half plane,
passivity on the UHP grid, and the vanishing closed contour; the sum
rule saturating at exactly \(\sigma_L\gamma_1=\omega_{\rm pl}^2\).

### 10.3 Reproduction table

In exact monomial algebra: \(\sigma_L=10\pi T/9L\) (\(5/3\) of Gate
709), \(\lambda_B=9L/(5\pi TR^2)\) (\(3/5\) of Gate 709),
\(M_h=\pi^2R/(4g^2)\), \(M_h\omega_{\rm pl}^2=5\pi^2RT^2/36
=\chi_f+\chi_{\rm pair}+\chi_{\rm sea}\) with the \((1+1+3)/36\)
split, and \(C'^2/C^2=9/25\) -- Gate 717's \(C'=(3/5)C\) as an exact
square identity with the powers \(L\,g^2\,y^{-5/2}\) pinned.

### 10.4 Verdict

All fourteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT G -- GAUSSIAN BATH SYNTHESIZED: ONE DRUDE KERNEL, FULLY SPECIFIED BY THE TWO DERIVED NUMBERS (OMEGA_PL^2, GAMMA_1) AND THE TEMPERATURE, SATISFIES THE CLASSICAL FDT, IS CAUSAL AND PASSIVE, SATURATES THE DRUDE SUM RULE AT EXACTLY THE DERIVED PLASMA WEIGHT, AND REPRODUCES EVERY DERIVED BATH OUTPUT OF GATES 708--721; THE BATH'S SOURCED CONTENT REMAINS THE FLAT COLLISION COEFFICIENT PER UNIT LOG AND THE NLL CONSTANT C_1'S BAND; NON-GAUSSIAN CORRECTIONS STAY OPEN.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"causality_pole":"unique pole at omega = -i gamma_1, strictly lower half plane; gamma_1 > 0 by Gate 714","exit":"G","fdt_classical":"S(omega)/(2 Re sigma(omega)) = T for all omega: one temperature, one kernel, noise and friction jointly","gate":722,"gaussian_content":"the functional is fully specified by (omega_pl^2, gamma_1, T); no third parameter exists to fit","influence_functional_derived":true,"kernel":"sigma(omega) = omega_pl^2/(gamma_1 - i omega) = sigma_L gamma_1/(gamma_1 - i omega); noise S(omega) = 2 T Re sigma","kernel_dc":"sigma(0) = sigma_L = omega_pl^2/gamma_1 exactly","kernel_inertial":"-i omega sigma -> omega_pl^2 with monotone 1/omega^2 deviation on the dyadic ladder","kk_contour":"closed UHP rectangle contour integral vanishes within 1e-9 sigma_L gamma_1","new_row":"S40-BATHSYNTH [COND]","nll_value_asserted":false,"noise_positivity":"Re sigma(omega) = omega_pl^2 gamma_1/(gamma_1^2 + omega^2) > 0 and even, exact","non_gaussian_status":"open: Schwinger--Keldysh matching beyond the Gaussian order is unregistered","passivity":"Re sigma(x + i y) > 0 on the UHP rational grid: positive-real (passive) response","physical_rate_derived":false,"rate_correction_applied":false,"reproduction_lambda_B":"lambda_B = |lambda_-|/sigma_L = 9 L/(5 pi T R^2), exact monomial","reproduction_numerator_split":"M_h omega_pl^2 = 5 pi^2 R T^2/36 = chi_f + chi_pair + chi_sea with the (1+1+3)/36 split, M_h = pi^2 R/(4 g^2)","reproduction_rate_constant":"C'^2 = 3 pi^3/200, C'^2/C^2 = 9/25: Gate 717's C' = (3/5) C as an exact square identity; powers L g^2 y^(-5/2) pinned","reproduction_ratio_709":"sigma_L x 5/3 and lambda_B x 3/5 against Gate 709, exact","reproduction_sigma_L":"sigma_L = 10 pi T/(9 L), exact monomial","scope":"Gaussian bath synthesis: one Drude influence functional owns every derived bath output; FDT, causality, passivity and sum rule exact","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","sourced_content":"the flat Arnold--Yaffe collision coefficient per unit log (Gate 708's pin) and the NLL constant c1's band (Gate 721)","sum_rule":"int (domega/pi) Re sigma = sigma_L gamma_1 = omega_pl^2: the Drude weight saturates at exactly the derived plasma weight","time_domain":"eta(t) = sigma_L gamma_1 exp(-gamma_1 t) theta(t): Laplace transform reproduces sigma within 1e-8; int eta = sigma_L within 1e-10"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `9b394324ceac1c2e43a33b824b9f1b934b1866ae6726f116591c3ec205137854`;
- evaluation-proof SHA-256: `764754c98a0d3223f9dbb7c7584edf3937a6aca6b8d2bd57dec14dc3ed235121`;
- script SHA-256: `1eea4b3af3817f489982aefe61a213038e1f76ca3a2d8354d83b37072446a6d7`;
- payload SHA-256: `a77e25cc4a973d576b2fde9fabff0db8198749e66625c72e588c3715f5d93152`;
- common semantic ID: `sc722-a77e25cc4a973d576b2f`;
- certificate totals: **14/14 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT G -- GAUSSIAN BATH SYNTHESIZED: ONE DRUDE KERNEL, FULLY SPECIFIED BY THE TWO DERIVED NUMBERS (OMEGA_PL^2, GAMMA_1) AND THE TEMPERATURE, SATISFIES THE CLASSICAL FDT, IS CAUSAL AND PASSIVE, SATURATES THE DRUDE SUM RULE AT EXACTLY THE DERIVED PLASMA WEIGHT, AND REPRODUCES EVERY DERIVED BATH OUTPUT OF GATES 708--721; THE BATH'S SOURCED CONTENT REMAINS THE FLAT COLLISION COEFFICIENT PER UNIT LOG AND THE NLL CONSTANT C_1'S BAND; NON-GAUSSIAN CORRECTIONS STAY OPEN**.
