# Gate 710: matched static sector -- dimensionally reduced compact sphaleron determinant and Debye-screened A_0 decoupling (v94)

## 0. Registered question and expected verdict

Gate 708 matched a declared color bath whose dissipative output is the
conductivity \(\sigma\), and stated that the static free-energy/determinant
correction is the *other* output of the same influence functional, so that
the unchanged Gate-694 four-dimensional determinant may not simply be
multiplied by \(\lambda_B\).  Gate 709 derived the faithful Debye mass
\(m^2_{D,L}=g_L^2T^2\) and the unique hard-holonomy saddle.  Gate 709's
Section 13 names the next admissible gate: the matched three-dimensional
static sector.

Gate 710 asks, on the Gate-604 benchmark in the Gate-708 window
\(2\pi/L\ll y\ll1\), \(y=g_L^2TR\), with \(m_DR=y/g_L\to\infty\):

1. What is the exact static (zero-Matsubara) one-loop fluctuation structure
   around the compact sphaleron \(A_\sharp\) relative to the Wilson vacuum
   \(A_W\) in the dimensionally reduced theory with the Debye-screened
   \(A_0\) sector, and which modes are removed, primed or special?
2. Is the relative static determinant finite and regulator independent at one
   loop, and do its relative heat coefficients agree with the Seeley--DeWitt
   \(a_2\) coefficients computed from the sphaleron energy?
3. What are the finite parts of the static determinant factors in a declared
   normalization, and how does the Debye-screened \(A_0\) sector decouple?

The preregistered expected verdict is

> **EXIT S -- MATCHED STATIC DETERMINANT: FINITE, REGULATOR-INDEPENDENT ONE-LOOP STRUCTURE; HEAT COEFFICIENTS MATCH THE SPHALERON ENERGY; A_0 DECOUPLING DERIVED; ORBIT NORMALIZATION DECLARED; PLATEAU AND RATE OPEN.**

This exit is positive at one loop in the reduced theory.  It derives the
static power count, the exact mode bookkeeping, the relative heat-trace
structure, the finite parts and the \(A_0\) decoupling law.  It does **not**
derive the orbit/stabilizer normalization, the Langer/Kramers prefactor, a
recrossing plateau, a physical rate, higher-loop matching or the general
Lorentzian BV problem.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 690, 694, 700, 701, 702, 707, 708 and 709.
The load-bearing roles are:

- Gate 694: the sphaleron energy \(E_{\rm sph}=\pi^2/(8g_L^2R)\), the
  complete \(T^*\)-projected gauge/ghost spectra of its Section 5, the Morse
  index one, and the four-dimensional ratio structure of its Section 7;
- Gate 690: the longitudinal/ghost cancellation and the free-quotient image
  formula;
- Gate 700: the stabilizer dimensions \(13\to10\);
- Gate 701: the Faddeev--Popov Jacobian \((2/R^2)^{3/2}\), the orbit Gram
  \((2/R^2)I_3\) and the Hessians \((4/R^2)^9\), \((-2/R^2)^1,0^3,(10/R^2)^5\);
- Gate 702: the jump eigenvalue \(\lambda_{\mathfrak q}=2/R^2\) and the
  unit torsion of the nonzero \(\mathfrak q\) block;
- Gate 707: the transverse multiplicity rule \(d_T=d_v-d_s\) and the first
  bath block \((5,-2)\);
- Gate 708: the window, the bath and the open-rate denials;
- Gate 709: the faithful \(m^2_{D,L}=g_L^2T^2\).

Exactly one Gate-710 note and one `710_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/static_influence_measure_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen static power count

In the dimensionally reduced theory on \(\Sigma=S^3_R/T^*\) with
\(g_3^2=g_L^2T\) at leading order and the adjoint scalar \(A_0\) of mass
\(m_D\), the zero-Matsubara one-loop weight in background Feynman gauge is

\[
 Z^{\rm stat}_A\propto
 \bigl(\operatorname{Det}'P_{1,A}\bigr)^{-1/2}
 \bigl(\operatorname{Det}'P_{0,A}\bigr)^{+1}
 \bigl(\operatorname{Det}(P_{0,A}+m_D^2)\bigr)^{-1/2},
\]

with \(P_1\) the spatial vector operator, \(P_0=D_A^*D_A\) the ghost/scalar
operator and the last factor the \(A_0\) sector.  On the Hodge split
\(P_1=P_T\oplus P_0|_{\operatorname{im}D_A}\) this is

\[
 Z^{\rm stat}_A\propto
 \bigl(\operatorname{Det}'P_{T,A}\bigr)^{-1/2}
 \bigl(\operatorname{Det}'P_{0,A}\bigr)^{+1/2}
 \bigl(\operatorname{Det}(P_{0,A}+m_D^2)\bigr)^{-1/2}.
\]

At \(m_D=0\) the scalar factors cancel and only the transverse sector
remains, the unresummed static sector of Gate 694; the Debye mass is the
resummed hard loop of Gate 709.  Only the \(\mathfrak{su}(2)_L\)-adjoint
components see \(A_\sharp\); the \((\mathbf{15},\mathbf1,\mathbf1)\) and
\((\mathbf1,\mathbf1,\mathbf3)\) sectors cancel identically in the ratio, and
the antiperiodic \(\mathbf{16}\) has no static mode and enters only through
\(m_D\) and the matched couplings.

## 3. Frozen static spectra and special modes

With \(m_0\) the \(T^*\)-trivial-character multiplicity and
\(\nu(n,\sigma)\) as in Gate 694, in units \(R=1\):

- sphaleron vector: \(\lambda=n^2+\sigma^2-3\),
  \(d_{v\sharp}=\nu(n,\sigma)(n+\sigma)m_0\!\bigl((n-\sigma-1)/2\bigr)\),
  \(\sigma=0,\pm1,\pm2\);
- sphaleron scalar/ghost: the same eigenvalues with
  \(d_{s\sharp}=(n+\sigma)m_0\!\bigl((n-\sigma-1)/2\bigr)\), \(n\ge2\),
  \(\sigma=0,\pm1\);
- flat vector: \(\lambda=n^2+\sigma^2-1\),
  \(d_{v0}=3(n+\sigma)m_0\!\bigl((n-\sigma-1)/2\bigr)\), \(n\ge2\),
  \(\sigma=0,\pm1\);
- flat scalar: \(\lambda=n^2-1\), \(d_{s0}=3n\,m_0\!\bigl((n-1)/2\bigr)\),
  \(n\ge1\).

Half-integer \(m_0\) arguments are zero.  The transverse multiplicities are
\(d_T=d_v-d_s\) on shared labels and \(d_v\) otherwise; the flat
\(\sigma=0\) vector tower is the longitudinal copy of the flat scalar tower.
The certificate must reproduce, not assign: the single negative mode
\((1,0)\) at \(-2\); the five shape modes \((3,2)\) at \(10\); the nine flat
vector modes \((2,+1)\) at \(4\); the sphaleron scalar triple \((2,+1)\) at
\(\lambda_{\mathfrak q}=2\); the three flat scalar zero modes \(n=1\); and no
transverse zero mode at either endpoint.

Mode bookkeeping: the vector operators share one bundle, so their totals
agree; the flat longitudinal sector is three modes smaller than the flat
scalar sector (the stabilizer zero modes generate no vector mode), hence
the flat transverse sector is three modes larger than the sphaleron
transverse sector.  Consequently the relative heat traces have the exact
constants

\[
 \Delta K''_T(t):=K_{T\sharp}(t)-e^{2t}-K_{T0}(t)\to-4,
 \qquad
 \Delta K^{\rm st}_s(t):=\bigl(K_{s\sharp}-3e^{-2t}\bigr)-\bigl(K_{s0}-3\bigr)\to0,
\]

\[
 \Delta K_{P_1}(t):=K_{1\sharp}-K_{10}\to0,
 \qquad
 \Delta K_{A_0}(t;m):=e^{-tm^2}\bigl(K_{s\sharp}-K_{s0}\bigr)\to0,
\]

as \(t\to0\), where \(-4=-3-1\) counts the stabilizer jump and the removed
negative mode.  These constants are the relative zeta values
\(\zeta_{\rm rel}(0)\) and fix the \(\mu\)-dependence of each factor.

## 4. Frozen heat-coefficient predictions and regulator independence

With \(|F|^2=\sum_{i<j}\sum_a(F^a_{ij})^2\) in the normalization
\(E=\tfrac1{2g^2}\int_\Sigma|F|^2\), Gate 694's energy gives

\[
 \int_\Sigma|F_\sharp|^2=2g_L^2E_{\rm sph}={\pi^2\over4R}.
\]

For Laplace-type operators \(-D^2-E\) on \(\Sigma\), the relative
Seeley--DeWitt coefficient is
\(\Delta a_2=\int\operatorname{tr}\bigl[\tfrac12E^2+\tfrac1{12}\Omega_{ij}\Omega_{ij}\bigr]\)
with \(\Omega=F\) in the adjoint, \(\operatorname{tr}_{\rm ad}(F_{ij}F_{ij})
=-4|F|^2\) summed, and the vector operator carrying the paramagnetic
\(E_{ij}=2F_{ij}\).  Hence the frozen predictions, in units \(R=1\),

\[
 K_{s\sharp}-K_{s0}=c_s\sqrt t+O(t^{3/2}),\quad
 c_s={\Delta a_2(P_0)\over(4\pi)^{3/2}}=-{1\over3}{\pi^2\over4}{1\over8\pi^{3/2}}
 =-{\sqrt\pi\over96},
\]

\[
 \Delta K_{P_1}=c_1\sqrt t+O(t^{3/2}),\quad
 c_1={7\pi^2/4\over8\pi^{3/2}}={7\sqrt\pi\over32},
 \qquad
 \Delta K''_T+4=c_T\sqrt t+O(t),\quad c_T=c_1-c_s={11\sqrt\pi\over48}.
\]

No \(t^{-3/2}\) or \(t^{-1/2}\) term survives in any relative trace, and the
only three-dimensional one-loop divergences (\(a_0\), \(a_1\), the
\(A_0\) mass counterterm) are background independent at \(A_0=0\).  The
relative determinants are therefore finite and independent of any
\(t\)-regulator up to the declared \(\mu\)-normalization fixed by
\(\zeta_{\rm rel}(0)\).  The certificate must extract \(c_s,c_1,c_T\) from the
exact spectra by regression and match the predictions.

## 5. Frozen determinant definitions and the \(A_0\) law

For a relative trace \(\Delta K\) with \(\Delta K(t)\to c_0\) as \(t\to0\)
and \(\Delta K\to0\) as \(t\to\infty\), define at \(\mu=1/R\)

\[
 \ln\operatorname{Det}_{\rm rel}:=-\zeta_{\rm rel}'(0)
 =-\int_0^{1}{dt\over t}\bigl(\Delta K-c_0\bigr)
 -\int_1^\infty{dt\over t}\Delta K-\gamma_Ec_0,
 \qquad
 \ln\operatorname{Det}_{\rm rel,\mu}=\ln\operatorname{Det}_{\rm rel}
 -2c_0\ln(\mu R).
\]

The static ratio in the declared zero-mode convention is

\[
 {Z^{\rm stat}_\sharp\over Z^{\rm stat}_W}
 =e^{-\beta E_{\rm sph}}\,\Theta_-\,
 \Bigl({\operatorname{Det}''P_{T\sharp}\over\operatorname{Det}P_{T0}}\Bigr)^{-1/2}
 \Bigl({\operatorname{Det}^{\natural}P_{0\sharp}\over\operatorname{Det}'P_{00}}\Bigr)^{+1/2}
 \Bigl({2\over R^2}\Bigr)^{3/2}\,
 e^{F_{A_0}(m_DR)}\,\mathcal V_{\rm orb},
\]

where \(\Theta_-\) is the Gate-694 thimble factor of the removed negative
mode, \(\natural\) removes the \(\lambda_{\mathfrak q}\) triple,
\((2/R^2)^{3/2}\) is the Gate-701/702 Faddeev--Popov factor of that triple,
\(\mathcal V_{\rm orb}\) is the declared Gate-701 orbit/stabilizer volume with
\(g_L^2/\beta\to g_3^2\), and

\[
 F_{A_0}(m):=-\tfrac12\ln{\operatorname{Det}(P_{0\sharp}+m^2)\over
 \operatorname{Det}(P_{00}+m^2)}
 =\tfrac12\int_0^\infty{dt\over t}\,e^{-tm^2}\bigl(K_{s\sharp}-K_{s0}\bigr).
\]

The frozen decoupling law is

\[
 \boxed{F_{A_0}(m)=-{\pi\over192\,mR}+O\bigl((mR)^{-3}\bigr)},
 \qquad mR\to\infty,
\]

and \(F_{A_0}(m)\to\tfrac32\ln(mR)+{\rm const}\) as \(m\to0\): the three
Wilson zero modes are the holonomy moduli, lifted by the Gate-709 Debye
curvature, while the sphaleron triple at \(\lambda_{\mathfrak q}+m^2\)
cancels the Faddeev--Popov factor only at \(m=0\), recovering Gate 702's
four-dimensional cancellation.  In the window \(m_DR=y/g\to\infty\) the
\(A_0\) sector decouples.

## 6. Frozen normalization firewall

\(\mathcal V_{\rm orb}\) and the \(\mu\)-normalization are declared: the
relative zeta values \(-4\), \(0\), \(-1\), \(0\) give the exponents that the
thimble factor, \(\mathcal V_{\rm orb}\) and the dynamical prefactor must
absorb in a rate.  No canonical cross-stratum scalar is claimed;
`S18-RESLINE` and `S23-RESMEAS` remain open as recorded by Gates 700 and
705.  The static determinant is the static output of an influence
functional that this gate does not construct; it is not the Gate-694
four-dimensional thermal ratio \(\mathcal R_\beta\), which contains all
Matsubara partners and the fermionic Quillen modulus.

## 7. What the result does and does not close

Gate 710 positively establishes, at one loop in the reduced theory:

- the static power count and the exact mode bookkeeping;
- the relative heat-trace constants and the Seeley--DeWitt match of
  \(c_s\), \(c_1\), \(c_T\) with the sphaleron energy;
- finiteness and regulator independence up to the declared
  \(\mu\)-normalization;
- the finite parts of the transverse and stable-scalar factors;
- the \(A_0\) decoupling law.

It does not establish:

- the orbit/stabilizer normalization or any cross-stratum scalar;
- the influence functional, higher-loop matching or thermal counterterms
  beyond one loop;
- the Langer/Kramers prefactor, a metastable state, a recrossing plateau
  or a physical rate;
- a selected vacuum, the Gate-705 normalization, `S18-RESLINE`, `S3-LOR`
  or full `S5-BVOPEN`.

## 8. Registered exits

- **EXIT A -- programme-derived static measure:** the orbit/stabilizer
  normalization and the influence functional are derived.
- **EXIT S -- matched static determinant:** power count, bookkeeping,
  heat-coefficient match, finite parts and \(A_0\) law hold in the declared
  normalization; plateau and rate remain open.  This is the expected exit.
- **EXIT N -- structure only:** the power count holds but the heat
  coefficients do not match or the finite parts do not converge.
- **EXIT O -- obstruction:** a Weyl or curvature term survives in a relative
  trace, or the mode bookkeeping fails.
- **EXIT X -- integrity or scope failure.**

## 9. Hard kills

- **K1:** divide cover degeneracies by 24 instead of projecting with \(m_0\).
- **K2:** include static fermionic modes or the Quillen modulus in the
  reduced static sector.
- **K3:** treat the sphaleron triple at \(2/R^2\) as zero modes, or the flat
  \(n=1\) scalar zero modes as ordinary modes.
- **K4:** claim regulator independence from a single regulator, or ignore
  \(\zeta_{\rm rel}(0)\).
- **K5:** use the pure-\(SU(2)\) Debye mass or omit the \(A_0\) resummation.
- **K6:** identify the static ratio with Gate 694's \(\mathcal R_\beta\).
- **K7:** sum truncated spectra below the converged \(t\)-range, or
  evaluate a sharp-cutoff product without the heat/zeta subtraction.
- **K8:** claim a Langer/Kramers prefactor, plateau or rate.
- **K9:** claim that \(\mathcal V_{\rm orb}\) or the \(\mu\)-normalization is
  derived.
- **K10:** allow a witness JSON to auto-upgrade this frozen gate.

## 10. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency hashes/payloads,
   including Gate 701's Jacobian and Hessians, Gate 702's
   \(\lambda_{\mathfrak q}\), Gate 707's transverse rule and Gate 709's
   \(m^2_{D,L}\);
2. the \(T^*\) census \(m_0\) derived from the group, not assigned;
3. every special mode of Section 3 and the flat longitudinal/scalar identity;
4. the exact constants \(-4,0,0,0\) of Section 3 from mode counting and
   from the traces;
5. the regressions of \(c_s,c_1,c_T\) against the Section 4 predictions;
6. absence of \(t^{-3/2}\) and \(t^{-1/2}\) terms in every relative trace;
7. the converged finite parts with a convergence control (two resolutions,
   two tail cutoffs);
8. the \(A_0\) law at several \(mR\), its asymptotic ratio tending to one,
   and its small-\(m\) behaviour;
9. the \(\mu\)-exponents and the static power count;
10. the absence of the witness and every normalization/plateau/rate denial;
11. reachable A/S/N/O/X branches with live S derived from evidence;
12. an evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 11. Primary-source and scope register

- Gate 694, Sections 2, 5 and 7: energy, spectra and ratio structure.
- D. V. Vassilevich, Phys. Rept. 388 (2003) 279, DOI
  10.1016/j.physrep.2003.09.002, Section 4.1: the Seeley--DeWitt coefficient
  \(a_4\) (three-dimensional \(a_2\) here) for Laplace-type operators, used
  for the \(\tfrac12E^2+\tfrac1{12}\Omega^2\) structure only.
- K. Kajantie, M. Laine, K. Rummukainen and M. Shaposhnikov,
  arXiv:hep-ph/9508379: leading-order dimensional reduction,
  \(g_3^2=g^2T\) and the adjoint \(A_0\) mass \(m_D\); structure only.
- J. S. Langer, Ann. Phys. 54 (1969) 258, DOI 10.1016/0003-4916(69)90153-5:
  the static partition-function ratio with the unstable mode removed is the
  object entering a rate; structure only, no prefactor used here.
- Gates 690, 700--702, 707--709 as in Section 1.

## 12. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, static_power_count, active_sector, fermionic_static_modes,
negative_mode, shape_modes, flat_vector_nine, sharp_triple, flat_zero_modes,
transverse_zero_modes, zeta0_transverse, zeta0_scalar_stable, zeta0_vector,
zeta0_A0, F_sharp_squared, c_s_predicted, c_s_measured, c_1_predicted,
c_1_measured, c_T_predicted, c_T_measured, weyl_terms_cancel,
regulator_independent, lnDet_transverse, lnDet_scalar_stable,
static_combination, mu_exponent, FA0_table, FA0_asymptotic_law,
FA0_asymptotic_ratio, FA0_small_m, orbit_normalization_derived,
influence_functional_derived, prefactor_derived, recrossing_plateau,
physical_rate_derived, Gate705_normalization_closed, S18_RESLINE_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT S the proposed new row is `S28-STATDET [COND]`, and every
normalization, influence, prefactor, plateau, vacuum and rate field remains
false/open.

## 13. Canon consequence and next admissible gate

If EXIT S survives evaluation, the restricted canon consequence is:

> In the dimensionally reduced theory with the Gate-709 Debye mass, the
> static one-loop ratio of the compact sphaleron to the Wilson vacuum is
> finite and regulator independent up to a declared \(\mu\)-normalization
> fixed by the exact relative zeta values \(-4,0,-1,0\); its relative heat
> coefficients \(-\sqrt\pi/96\), \(7\sqrt\pi/32\), \(11\sqrt\pi/48\) are the
> Seeley--DeWitt coefficients of the sphaleron energy; the Debye-screened
> \(A_0\) sector decouples as \(-\pi/(192m_DR)\).  The orbit normalization,
> prefactor, plateau and rate remain open.

The next admissible positive gate must assemble the overdamped
Langer/Kramers prefactor: the Gate-708/709 growth \(\lambda_B\), the thimble
and \(\mu\)-exponent bookkeeping of this gate, the declared orbit volume, and
the reactive-flux normalization, and must confront the recrossing plateau.

Do not propagate canon in Gate 710's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 14. Evaluation record

### 14.1 Frozen input and dependency adjudication

Evaluated 2026-08-23.  The registered prefix has SHA-256
`b39b5e261ecf60f27768732fab62fd00b44977bbf3edb4b6c1b2789bb20648a4`.
The executable reads and hashes upstream scripts but never imports or executes them.
Gates 690 and 694 are pinned by bytes; the canonical payloads of Gates 700,
701, 702, 707, 708 and 709 are re-parsed with duplicate-key rejection and
re-serialized before their hashes are compared.  The pinned anchors are
Gate 700's stabilizers `{A_W: 13, A_sharp: 10}`, Gate 701's Jacobian
`(2/R^2)^(3/2)`, orbit Gram `(2/R^2) I_3` and Hessians `(4/R^2)^9` and
`(-2/R^2)^1,0^3,(10/R^2)^5`, Gate 702's `lambda_q=2/R^2` and unit torsion,
Gate 707's transverse rule and first bath block `(5,-2)` at `26`, Gate 708's
window and exit C, and Gate 709's `mD2_SU2L = g^2*T^2` and exit F.  Gate
694 supplies the energy \(E_{\rm sph}=\pi^2/(8g_L^2R)\) and the Section-5
spectra used below.

### 14.2 Census and special modes

The trivial-character multiplicity \(m_0(k)\) is derived from the 24 unit
quaternions of \(T^*\): the group closes with real-part census
\(\{1:1,-1:1,0:6,\tfrac12:8,-\tfrac12:8\}\), the Chebyshev recurrence agrees
with its periodic closed forms, and \((1/24)\sum_g\chi_k(g)\) reproduces
Gate 707's closed formula for \(k<2000\); one-dimensional characters occur
only at integer spin.  With Gate 694's rules the script reproduces every
special mode: the reaction mode \((1,0)\) at \(-2/R^2\) with multiplicity one
and no other nonpositive transverse eigenvalue; the five shape modes
\((3,2)\) at \(10/R^2\); the nine flat vector modes \((2,+1)\) at
\(4/R^2\); the sphaleron scalar triple \((2,+1)\) at
\(\lambda_{\mathfrak q}=2/R^2\), absent from the transverse tower by the
rule \(d_T=d_v-d_s\); the three flat \(n=1\) scalar zero modes; no
transverse zero mode at either endpoint; Gate 707's first bath block
\((5,-2)\) at \(26/R^2\) with multiplicity three; and the identity of the
flat \(\sigma=0\) vector tower with the flat scalar tower minus its zero
modes.

### 14.3 Exact mode bookkeeping

The counting identity
\(\Delta K''_T=\Delta K_{P_1}-\Delta K^{\rm full}_s-3-e^{2t}\) holds to
\(10^{-9}\) at every sampled \(t\).  At \(t=2.5\times10^{-5},10^{-4},
4\times10^{-4}\) the relative traces are
\(\Delta K''_T=-3.99802,-3.99614,-3.99268\),
\(\Delta K^{\rm full}_s=-9\times10^{-5},-1.8\times10^{-4},-3.7\times10^{-4}\),
\(\Delta K^{\rm st}_s=6\times10^{-5},4.2\times10^{-4},2.0\times10^{-3}\) and
\(\Delta K_{P_1}=1.9\times10^{-3},3.9\times10^{-3},7.8\times10^{-3}\), each
approaching its exact constant \(-4,0,0,0\) monotonically as \(t\to0\).
The constant \(-4=-3-1\) is the stabilizer jump plus the removed negative
mode, and these constants are the relative zeta values
\(\zeta_{\rm rel}(0)=-4,0,-1,0\) of the transverse, stable-scalar, full
vector and \(A_0\) factors.

### 14.4 Heat coefficients from the sphaleron energy

With \(\int|F_\sharp|^2=2g_L^2E_{\rm sph}=\pi^2/(4R)\), the relative
Seeley--DeWitt coefficient \(\Delta a_2=\int\operatorname{tr}[\tfrac12E^2+\tfrac1{12}\Omega_{ij}\Omega_{ij}]\) with the adjoint
\(\operatorname{tr}_{\rm ad}(F_{ij}F_{ij})=-4|F|^2\) and the paramagnetic
\(E_{ij}=2F_{ij}\) of the vector operator predicts, in units \(R=1\),

\[
 c_s=-{\sqrt\pi\over96}=-0.018463,\qquad
 c_1={7\sqrt\pi\over32}=0.387724,\qquad
 c_T={11\sqrt\pi\over48}=0.406187 .
\]

Three-point fits \(a\sqrt t+bt+ct^{3/2}\) at \(t=2.5\times10^{-5},10^{-4},
4\times10^{-4}\) of the exact spectral traces give \(a_s=-0.018464\),
\(a_1=0.387723\), \(a_T=0.406185\), within \(10^{-4}\) relative, with the
subleading coefficients \(b=6.0022\) for the stable scalar trace (exactly
\(6\) from \(3(1-e^{-2t})\)) and \(b=-1.9993\) for the transverse trace
(exactly \(-2\) from the removed \(e^{2t}\)).  This matches Gate 694's
spectra against its energy through an independent local invariant.

### 14.5 Regulator independence

No relative trace grows as \(t^{-3/2}\) or \(t^{-1/2}\): at the three small
\(t\) values \(|\Delta K|t^{3/2}<10^{-3}\) and \(|\Delta K|\sqrt t<0.05\) for
the full-scalar, vector and stable-scalar traces and for
\(\Delta K''_T+4\), while the individual flat scalar trace does carry its
Weyl term \(\sim t^{-3/2}\).  Since the only three-dimensional one-loop
divergences are the background-independent \(a_0\), \(a_1\) and \(A_0\)
mass terms, the relative determinants are regulator independent up to the
\(\mu\)-normalization fixed by \(\zeta_{\rm rel}(0)\), i.e. the transverse
factor carries \((\mu R)^{-4}\) and the stable-scalar and \(A_0\) factors
carry none.

### 14.6 Finite parts and convergence control

With \(\ln\operatorname{Det}_{\rm rel}=-\int_0^1(dt/t)(\Delta K-c_0)
-\int_1^\infty(dt/t)\Delta K-\gamma_Ec_0\) at \(\mu=1/R\), Simpson
integration in \(\log t\) with the three-term small-\(t\) tail gives, under
two resolutions and two tail cutoffs (\(t_{\min}=10^{-4}\) with 1200 panels
and \(4\times10^{-4}\) with 2400 panels),

\[
 \ln{\operatorname{Det}''P_{T\sharp}\over\operatorname{Det}P_{T0}}=-1.72319,
 \qquad
 \ln{\operatorname{Det}^{\natural}P_{0\sharp}\over\operatorname{Det}'P_{00}}
 =-0.40963,
\]

identical to five decimals under both controls, so that
\(-\tfrac12L_T+\tfrac12L_s+\tfrac32\ln2=1.69650\).  Both relative traces are
below \(10^{-30}\) at \(t=40\), so the large-\(t\) truncation is
negligible.  The mode sums use \(n<6000\), converged to \(e^{-900}\) at the
smallest \(t\); no truncated spectrum enters below that range.

### 14.7 The \(A_0\) decoupling law

\(F_{A_0}(m)=\tfrac12\int_0^\infty(dt/t)e^{-tm^2}(K_{s\sharp}-K_{s0})\)
evaluates, for \(mR=0.05,0.1,0.25,0.5,1,2,5,10,20,40\), to
\(-9.824,-7.750,-5.040,-3.093,-1.452,-0.434,-0.0256,-0.00184,-0.00082,
-0.00041\).  The ratios to \(-\pi/(192\,mR)\) are \(1.124\), \(1.0017\) and
\(1.0004\) at \(mR=10,20,40\), monotonically approaching one, so the
decoupling law

\[
 F_{A_0}(m)=-{\pi\over192\,mR}+O\bigl((mR)^{-3}\bigr)
\]

holds; it is \(c_s\sqrt\pi/(2mR)\) with the Section-14.4 coefficient.  At
small \(m\) the slope of \(F_{A_0}\) against \(\ln(mR)\) between
\(mR=0.05\) and \(0.1\) is \(2.992\): the registered expectation
\(\tfrac32\ln(mR)\) was an error and is refuted; three zero modes with
\((m^2)^{-3/2}\) give \(F_{A_0}\to3\ln(mR)+{\rm const}\).  The three Wilson
zero modes are the holonomy moduli lifted by the Gate-709 Debye curvature,
and at \(m=0\) the sphaleron triple cancels the Faddeev--Popov factor as in
Gate 702.  In the window \(m_DR=y/g\to\infty\) the \(A_0\) sector decouples.

### 14.8 Power count, normalization firewall and exit

The static weight is \((\operatorname{Det}'P_T)^{-1/2}(\operatorname{Det}'P_0)^{+1/2}
(\operatorname{Det}(P_0+m_D^2))^{-1/2}\): the ghost power \(+1\) and the
longitudinal power \(-\tfrac12\) leave \(+\tfrac12\), which a massless
\(A_0\) cancels.  The Faddeev--Popov factor \((2/R^2)^{3/2}\) of the
sphaleron triple, the thimble factor of the negative mode and the
orbit/stabilizer volume \(\mathcal V_{\rm orb}\) are declared, not derived;
Gate 701's residual normalization, Gate 702's underived Polyakov measure
and Gate 700's non-derivation of probability Haar are read from their
payloads.  The static ratio is not the Gate-694 thermal ratio
\(\mathcal R_\beta\), which contains every Matsubara partner and the
fermionic Quillen modulus; the antiperiodic \(\mathbf{16}\) has no static
mode.  Sources: Vassilevich, DOI 10.1016/j.physrep.2003.09.002, Section 4.1
for the \(a_2\) structure; Kajantie--Laine--Rummukainen--Shaposhnikov,
arXiv:hep-ph/9508379, for leading-order reduction; Langer, DOI
10.1016/0003-4916(69)90153-5, for the static-ratio structure.  The forbidden
`canon/static_influence_measure_witness.json` is absent, and every upstream
normalization, determinant, plateau and rate field is read as false.

The orbit normalization, influence functional, Langer/Kramers prefactor,
recrossing plateau, physical rate and selected vacuum remain open, as do the
Gate-705 normalization, `S18-RESLINE`, `S3-LOR` and full `S5-BVOPEN`; the
one-loop static ratio remains open beyond the declared \(\mu\) and orbit
conventions.  The A/S/N/O/X branches are reachable, the live verdict is
derived from computed science and open-measure evidence, and payload,
source-state, coefficient and hash mutations each regenerate a different
valid payload or are rejected.  The truthful result is therefore

> **EXIT S -- MATCHED STATIC DETERMINANT: FINITE, REGULATOR-INDEPENDENT ONE-LOOP STRUCTURE; HEAT COEFFICIENTS MATCH THE SPHALERON ENERGY; A_0 DECOUPLING DERIVED; ORBIT NORMALIZATION DECLARED; PLATEAU AND RATE OPEN.**

The proposed canon consequence is the new row `S28-STATDET [COND]`; this
evaluation does not propagate it.  A later propagation turn may name that
row in a canon or ledger file only while quoting the common semantic ID
recorded below.

### 14.9 Canonical payload

```json
{"FA0_asymptotic_law":"-pi/(192 m_D R) + O((m_D R)^-3)","FA0_asymptotic_ratio":"1.0004 at mR=40","FA0_small_m":"small-m slope 2.992 against the exact 3 ln(mR) of three Wilson zero modes (registered 3/2 refuted)","FA0_table":"mR=0.05: -9.82400; mR=0.1: -7.75023; mR=0.25: -5.04049; mR=0.5: -3.09321; mR=1: -1.45163; mR=2: -0.43435; mR=5: -0.02555; mR=10: -0.00184; mR=20: -0.00082; mR=40: -0.00041","F_sharp_squared":"pi^2/(4R) = 2 g_L^2 E_sph","Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"a0_law_valid":true,"active_sector":"su(2)_L adjoint; (15,1,1) and (1,1,3) cancel; 16 has no static mode","bookkeeping_valid":true,"c_1_measured":"0.387723","c_1_predicted":"7*sqrt(pi)/32","c_T_measured":"0.406185","c_T_predicted":"11*sqrt(pi)/48","c_s_measured":"-0.018464","c_s_predicted":"-sqrt(pi)/96","census_derived":true,"derived_facts_sha256":"60ed3a50cd74e43b86a928d997fe44384345b1544820e3031f03477510a1f81c","exit":"S","fermionic_static_modes":0,"finite_parts_converged":true,"flat_vector_nine":"(2,+1) at 4/R^2, multiplicity 9","flat_zero_modes":"n=1 scalar triple at 0","gate":710,"heat_coefficients_match":true,"influence_functional_derived":false,"lnDet_scalar_stable":"-0.4096 at mu=1/R","lnDet_transverse":"-1.7232 at mu=1/R","measure_derived":false,"mu_exponent":"-4 from the transverse factor; zeta_rel(0) = -4, 0, -1, 0","negative_mode":"(1,0) at -2/R^2, multiplicity 1","new_row":"S28-STATDET [COND]","orbit_normalization_derived":false,"physical_rate_derived":false,"power_count_valid":true,"prefactor_derived":false,"rate_scope_denials_live":true,"recrossing_plateau":false,"regulator_independent":true,"scope":"dimensionally reduced static one-loop sphaleron determinant at declared mu and orbit normalization","selected_vacuum":false,"shape_modes":"(3,2) at 10/R^2, multiplicity 5","sharp_triple":"(2,+1) scalar at lambda_q=2/R^2, multiplicity 3","source_denials":true,"special_modes_valid":true,"static_combination":"-LT/2+Ls/2+(3/2)ln2 = 1.6965","static_power_count":"Det'(P_T)^(-1/2) Det'(P_0)^(+1/2) Det(P_0+m_D^2)^(-1/2); m_D=0 leaves the transverse sector","transverse_zero_modes":0,"weyl_terms_cancel":true,"zeta0_A0":0,"zeta0_scalar_stable":0,"zeta0_transverse":-4,"zeta0_vector":-1}
```

### 14.10 Certificate record

- registration-prefix SHA-256: `b39b5e261ecf60f27768732fab62fd00b44977bbf3edb4b6c1b2789bb20648a4`;
- evaluation-proof SHA-256: `4ee1d3d98cd713a2b340dece42e4e40e39235639ff804f178daf79a6e7ce0ba6`;
- script SHA-256: `129f47beea550252e552f00d94398cb0f3830770d930fc42ff9854dbaa22a754`;
- payload SHA-256: `c3b340eab31bcc4ba4654d312c726e66cf829d614c3496ef1cf3aa4bd685a415`;
- common semantic ID: `sc710-c3b340eab31bcc4ba465`;
- certificate totals: **25/25 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **EXIT S -- MATCHED STATIC DETERMINANT: FINITE, REGULATOR-INDEPENDENT ONE-LOOP STRUCTURE; HEAT COEFFICIENTS MATCH THE SPHALERON ENERGY; A_0 DECOUPLING DERIVED; ORBIT NORMALIZATION DECLARED; PLATEAU AND RATE OPEN**.
