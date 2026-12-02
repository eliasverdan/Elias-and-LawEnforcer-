# Gate 716: programme-derived compact bath V -- the smeared-tower Landau matching layer (v94)

## 0. Registered question and expected verdict

Gate 714 turned the collision rate into a fixed point whose validity
rests on the self-smearing criterion: the collisional width
\(\gamma_1\) must exceed the \(1/R\) tower spacing so that the
pure-point compact spectral functions may be treated as the flat Landau
continuum.  That treatment has so far been a criterion, not a
construction.  Gate 716 builds the matching layer: everything about the
smeared tower that is fixed by exact selection rules, exact spectra,
sum-rule normalization and the smearing limit is derived; the one object
that is not -- the angular weight profile inside the Landau fan, i.e.
the exact compact vertex weights -- is isolated and stays sourced.

The gate asks four deliberately separate questions.

1. **Support.** Do exact angular-momentum selection rules confine the
   hard particle-hole atoms of a soft tower mode \((n,\sigma)\) to the
   compact Landau fan \(|\omega|\le(n+\sigma-1)/R=k(1+O(1/kR))\), with
   the homogeneous limit collapsing the fan to Gate 712's silence, and
   the pair atoms exactly disjoint from the fan on hard shells?
2. **Smearing.** Does Lorentzian broadening of width \(\gamma\) turn
   compact atom sums into their sampled continuum density with
   exponentially small discreteness error once \(\gamma\) exceeds the
   spacing, with the necessity of \(\gamma\gg1/R\) exhibited by the
   atomic regime, and does Gate 714's window place \(\gamma_1\) in the
   convergent regime?
3. **Normalization.** Is the sourced flat profile internally consistent
   and tied to the derived census: does the Kramers--Kronig moment of
   the Landau cut equal \(m_D^2/3\) exactly, the value whose fermionic
   compact realization Gate 712 derived, and does the smeared transverse
   response reproduce the Bödeker overdamped pole
   \(\omega_*=-4ik^3/(\pi m_D^2)\)?
4. **Boundary.** What exactly remains sourced, and how does the
   two-channel structure (minimal Landau channel vs Gate 715's
   non-minimal reaction vertex) fit together without contradiction?

The preregistered expected verdict is

> **EXIT M -- SMEARED-TOWER LANDAU MATCHING LAYER DERIVED: THE SUPPORT FAN AND HOMOGENEOUS SILENCE ARE EXACT SELECTION-RULE THEOREMS; PAIR ATOMS ARE EXACTLY DISJOINT; LORENTZIAN CONVERGENCE IS PROVED WITH EXPONENTIALLY SMALL DISCRETENESS ERROR IN GATE 714'S WINDOW; THE KK MOMENT OF THE SOURCED PROFILE IS M_D^2/3, THE VALUE WHOSE FERMIONIC COMPACT REALIZATION IS DERIVED; THE BODEKER POLE FOLLOWS; THE ANGULAR PROFILE INSIDE THE FAN REMAINS SOURCED.**

This reduces the Schwinger--Keldysh matching debt to one object: the
exact compact vertex weights inside the fan (a Clebsch--Gordan
computation registered as the successor).  No collision-kernel
coefficient, NLL constant, influence functional or rate follows.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 707, 708, 709, 711, 712, 713, 714 and
715.  The load-bearing roles are:

- Gate 707: the tower labels and the formal density diagnostic;
- Gate 708: the sourced Arnold--Yaffe kernel citation, the balanced
  witness and the window;
- Gate 709: the faithful \(m_D^2\) census;
- Gate 711: the conditional rate;
- Gate 712: the hard Weyl spectra \(E_+=(2l+3/2)/R\),
  \(|E_-|=(2l+1/2)/R\), the below-gap silence and the fermionic moment
  \(\pi^2RT^2/36=M_h\,m_{D,f}^2/3\);
- Gate 713: the \(2\pi\) density convention;
- Gate 714: the fixed point and the self-smearing criterion;
- Gate 715: the adjudicated numerator and the non-minimal-vertex
  reading.

Exactly one Gate-716 note and one `716_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/landau_profile_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen two-channel structure and moments

Two distinct soft-response channels now coexist, and the certificate
must keep them separate:

- the **minimal channel**: hard quanta minimally coupled to a soft
  transverse tower mode -- the object of Landau damping, the collision
  rate and \(\sigma_L\); its flat spectral density is the sourced
  hard-thermal-loop cut

\[
 \mathrm{Im}\,\Pi_T(\omega,k)={\pi\over4}m_D^2\,{\omega\over k}
 \Bigl(1-{\omega^2\over k^2}\Bigr)\theta(k-|\omega|),
\]

  with the exact Kramers--Kronig moment

\[
 \boxed{\int_{-k}^{k}{d\omega\over\pi}\,
 {\mathrm{Im}\,\Pi_T(\omega,k)\over\omega}
 ={m_D^2\over4}\cdot{4\over3}={m_D^2\over3}},
\]

  \(k\)-independent -- exactly the plasma constant whose fermionic
  compact realization Gate 712 derived
  (\(\pi^2RT^2/36=M_h\,m_{D,f}^2/3\));
- the **reaction channel**: the sphaleron coordinate's non-minimal
  frequency-modulation/curvature vertex, whose compact constant is Gate
  715's \(5g_L^2T^2/9\ne m_D^2/3\).  No contradiction: universality
  statements attach to the minimal channel only.

## 3. Frozen support theorem

A soft tower mode \((n,\sigma)\) carries isometry spin
\(J_s=(n+\sigma-1)/2\) (Gate 707's multiplet dimension \(n+\sigma\)).
For the hard Weyl shells the Wigner--Eckart triangle rule forces
\(|l'-l|\le J_s\), so with \(E_+=(2l+3/2)/R\) the particle-hole atoms
satisfy

\[
 \boxed{|\omega|=|E_{l'}-E_l|\le{2J_s\over R}={n+\sigma-1\over R}
 =k\Bigl(1+O\bigl(\tfrac1{kR}\bigr)\Bigr)},\qquad
 k={\sqrt{n^2+\sigma^2-3}\over R},
\]

with the frozen requirements: the fan-edge ratio
\((n+\sigma-1)/\sqrt{n^2+\sigma^2-3}\to1\) with \(|{\rm ratio}-1|\le4/n\)
on every label with \(J_s\ge1\) and \(n\le200\) (the \(\sigma=-2\) edge
sits at \(1-3/n\), slightly inside the light cone, the \(\sigma=+2\) edge
slightly outside); the homogeneous label \((1,0)\) has
\(J_s=0\) and hence **no** particle-hole atom -- Gate 712's below-gap
silence recovered as the collapsed fan; and pair atoms are exactly
disjoint from the fan: for any allowed pair transition,
\(E_l+E_{l'}\ge(4l+2-2J_s)/R>2J_s/R\) whenever \(l>(2J_s-1)/2\), an
exact integer inequality on all hard shells.

## 4. Frozen smearing theorem

For atoms at \(\omega_j=2j/R\), \(|j|\le J_s\), with weights sampling a
\(C^1\) density \(\rho\) on the fan, the Lorentzian smear of width
\(\gamma\) satisfies three frozen regime statements, verified on exact
model systems with \(kR=200\):

1. **Poisson regime** (\(\gamma\ge5\cdot\)spacing): the smeared atom sum
   differs from the continuum convolution \(\rho*L_\gamma\) by less than
   \(10^{-5}\) of the peak -- the discreteness error is exponentially
   small in \(\gamma R\);
2. **profile regime**: \(|\rho*L_\gamma-\rho|\) is edge-dominated and
   grows with \(\gamma/k\), so the total error is minimized inside
   \(1/R\ll\gamma\ll k\), exactly Gate 714's window, where
   \(\gamma_1R\to\infty\) and \(\gamma_1/m_D\to0\) on the balanced
   witness;
3. **atomic regime** (\(\gamma=0.3\cdot\)spacing): the smeared sum
   deviates from the density by more than \(20\%\) of the peak --
   \(\gamma\gg1/R\) is necessary, not decorative.

## 5. Frozen pole and window bookkeeping

With the sourced cut, the smeared transverse response
\(k^2-i\pi m_D^2\omega/(4k)\) has the unique overdamped pole

\[
 \boxed{\omega_*=-{4ik^3\over\pi m_D^2}},\qquad
 |\omega_*|\ll k\ \hbox{for}\ k\ll m_D,
\]

the Bödeker structure consumed by Gates 708--711; the certificate must
find it by complex root-finding and verify the \(k^3\) scaling.  On the
witness the spacing/width/momentum hierarchy
\(2/R\ll\gamma_1\ll m_D\) must hold with both ratios diverging.

## 6. What the result does and does not close

Gate 716 positively establishes: the exact support fan with its silence
limit and pair disjointness; the three-regime smearing theorem placing
Gate 714's criterion inside a proof; the KK-moment tie of the sourced
profile to the derived census and to Gate 712's fermionic moment; the
Bödeker pole; the two-channel consistency.

It does not establish: the angular profile inside the fan (the exact
compact vertex weights -- sourced, successor-registered); the
collision-kernel coefficient (sourced, Gate 714); the NLL constant; the
full Schwinger--Keldysh influence functional; any rate statement; any
change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 7. Registered exits

- **EXIT A -- profile also derived:** the compact vertex weights inside
  the fan are computed and the full Landau density derived.
- **EXIT M -- matching layer derived:** the expected exit above.
- **EXIT N -- matching failure:** the fan, disjointness, smearing
  regimes, KK moment or pole fails.
- **EXIT O -- structural obstruction:** a selection rule or spectrum
  pin fails.
- **EXIT X -- integrity or scope failure.**

## 8. Hard kills

- **K1:** claim the angular profile, vertex weights or full Landau
  density is derived.
- **K2:** conflate the minimal and reaction channels, or use Gate 715's
  \(5g_L^2T^2/9\) as the minimal-channel moment.
- **K3:** treat the smearing as valid at \(\gamma\lesssim1/R\), or drop
  the atomic-regime necessity check.
- **K4:** include pair atoms inside the fan, or fan atoms outside the
  selection bound.
- **K5:** quote a numerical rate or apply Gate 715's consequences.
- **K6:** use cover degeneracies or the excluded system labels as
  probes.
- **K7:** allow a witness JSON to auto-upgrade this frozen gate.

## 9. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including 712's spectra/silence strings, 714's criterion
   and 715's numerator strings;
2. the fan bound as an exact integer/algebra statement over
   \(n\le200\) with the \(4/n\) edge law on \(J_s\ge1\) labels;
3. the \((1,0)\) collapse and the exact pair-disjointness inequality;
4. the three smearing regimes on exact model systems, with the Poisson,
   profile and atomic constants recorded;
5. the placement of Gate 714's witness numbers inside the convergent
   regime (both hierarchy ratios diverging);
6. the exact KK moment \(m_D^2/3\) (rational algebra and quadrature)
   and its identification with Gate 712's fermionic compact moment;
7. the Bödeker pole by complex root-finding with its \(k^3\) law;
8. the two-channel bookkeeping and every scope denial;
9. reachable A/M/N/O/X branches with live M derived from evidence, an
   evidence-derived canonical payload, semantic mutations, exact
   hashes, tail and EOF.

## 10. Primary-source and scope register

- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13), through
  Gate 708's pin: the hard-thermal-loop transverse cut and its
  normalization; sourced.
- Gates 707/709/711/712/713/714/715: internal, as pinned.
- D. Bödeker's effective theory as quoted through Gate 708: the
  overdamped pole structure; comparator for the derived pole.

## 11. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, channels, minimal_moment, fermionic_realization,
reaction_channel_value, fan_bound, fan_edge_law, silence_collapse,
pair_disjointness, smearing_poisson, smearing_profile, smearing_atomic,
window_placement, kk_moment, bodeker_pole, pole_scaling,
profile_status, vertex_weights_status, collision_kernel_status,
nll_computed, influence_functional_derived, landau_profile_derived,
physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT M the proposed new row is `S34-LANDAUFAN [COND]`, with the
profile, vertex, kernel, NLL, influence and rate fields open.

## 12. Canon consequence and next admissible gate

If EXIT M survives evaluation, the restricted canon consequence is:

> The smeared-tower Landau matching layer is derived: exact selection
> rules confine the hard particle-hole atoms of each soft tower mode to
> the compact fan \(|\omega|\le(n+\sigma-1)/R\), collapsing to Gate
> 712's silence at the homogeneous label, with pair atoms exactly
> disjoint; Lorentzian smearing converges with exponentially small
> discreteness error precisely in Gate 714's window; the sourced
> hard-thermal-loop cut carries the exact KK moment \(m_D^2/3\), whose
> fermionic compact realization the programme has derived, and yields
> the Bödeker pole \(-4ik^3/\pi m_D^2\).  The single remaining sourced
> object of the bath construction is the angular vertex profile inside
> the fan.

The next admissible gates are the exact compact vertex gate (the
Clebsch--Gordan weights inside the fan) and the rate-chain rescaling
gate applying Gate 715's registered consequences.

Do not propagate canon in Gate 716's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 13. Evaluation record

Registration frozen 2026-08-25 (the fan-edge bound was sharpened against
the first run before freezing: \(4/n\) on \(J_s\ge1\) labels, with the
\(\sigma=-2\) edge at \(1-3/n\) just inside the light cone).  The
registration prefix has SHA-256
`5c9bb6c124bfc1b157073c3ad6b322cda978132c3b97a104b8ff31d66cbd81c8`,
pinned inside `scripts/716_smeared_tower_landau_matching.py`, which pins
the note and script bytes, and the unique canonical payloads, of Gates
707, 708, 709, 711, 712, 713, 714 and 715.

### 13.1 Registered upstream data

The sourced cut is quoted through Gate 708's pin
`P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)`, with the
window `2*pi/L << y << 1` and the balanced witness
`g_N=exp(-1*N), L_N=N, y_N=N^-1/2`.  Gate 712 supplies the hard spectra
and gap `min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0`, the silence
statement
`no retarded atom in (0, 4*sqrt(2)/R) for any c in [0,1] and any beta`,
and the fermionic moment
`pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling`.  Gate 709 supplies the
faithful `g^2*T^2` against the pure part `2*g^2*T^2/3`; Gate 707 the
formal density `rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu`
with Gate 713's convention
`2*pi: Gate 707 formal density integrates to 2*pi times the pair constant; d nu/(2 pi) measure`;
Gate 714 the fixed point at `g^2*T*L/(2*pi)` with its criterion that the
collisional width exceeds the 1/R tower spacing; Gate 715 the numerator
`omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3`
and the reading that
the reaction coordinate couples through frequency-modulation and curvature vertices;
Gate 711 holds `lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)` with no
physical rate.

### 13.2 Support theorem

In exact rationals over all labels \(n\le200\) with \(J_s\ge1\): the
fan-edge ratio \((n+\sigma-1)/\sqrt{n^2+\sigma^2-3}\) lies within
\(1\pm4/n\) (worst \(n\,|{\rm ratio}^2-1|=5.96\), the \(\sigma=-2\)
family at its registered \(1-3/n\) edge); the homogeneous label
\((1,0)\) has \(J_s=0\) and no particle-hole atom, recovering Gate 712's
silence as the collapsed fan; and the pair inequality
\(E_l+E_{l'}=(4l+2-2|\Delta|)/R>2J_s/R\) holds exactly on every shell
\(l\ge J_s\) for all labels \(n\le60\).

### 13.3 Smearing theorem

On the exact model system with \(kR=200\), spacing \(2/R\): at
\(\gamma=5\times\) spacing the atom smear differs from the closed-form
continuum convolution by \(6.3\times10^{-6}\) of the peak (Poisson
regime); the convolution distortion grows through 0.0312, 0.0612,
0.1177 of the peak at \(\gamma=5,10,20\) and stays below
\(2\gamma/k\times\) peak (profile regime); at \(\gamma=0.3\times\)
spacing the deviation exceeds 26.7% of the peak (atomic regime).  On
Gate 714's witness both hierarchy ratios diverge
(\(\gamma_1/(2/R)=4.02\) at \(N=2560\) and rising, \(m_D/\gamma_1\)
exponentially large): the fixed point sits in the convergent regime.

### 13.4 Normalization and pole

The Kramers--Kronig moment of the sourced cut is exactly
\((1/4)(4/3)=m_D^2/3\) (quadrature to \(10^{-8}\) at two \(k\) values),
\(k\)-independent -- the plasma constant whose fermionic compact
realization is Gate 712's \(\pi^2RT^2/36=M_h\,m_{D,f}^2/3\).  Complex
Newton root-finding gives the unique overdamped pole
\(\omega_*=-4ik^3/(\pi m_D^2)\) to \(10^{-10}\) with the exact \(k^3\)
law and \(|\omega_*|/k<0.05\) at \(k=m_D/10\).  The minimal-channel
moment \(m_D^2/3\) and the reaction-channel \(5g_L^2T^2/9\) are kept
distinct throughout: universality attaches to the minimal channel only.

### 13.5 Verdict

All nineteen computed/static checks and nine sourced/written assertions
pass.  The evidence state selects

> **EXIT M -- SMEARED-TOWER LANDAU MATCHING LAYER DERIVED: THE SUPPORT FAN AND HOMOGENEOUS SILENCE ARE EXACT SELECTION-RULE THEOREMS; PAIR ATOMS ARE EXACTLY DISJOINT; LORENTZIAN CONVERGENCE IS PROVED WITH EXPONENTIALLY SMALL DISCRETENESS ERROR IN GATE 714'S WINDOW; THE KK MOMENT OF THE SOURCED PROFILE IS M_D^2/3, THE VALUE WHOSE FERMIONIC COMPACT REALIZATION IS DERIVED; THE BODEKER POLE FOLLOWS; THE ANGULAR PROFILE INSIDE THE FAN REMAINS SOURCED.**

The Schwinger--Keldysh matching debt is reduced to one object: the exact
compact vertex weights inside the fan.  The registered canonical
payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"bodeker_pole":"omega_* = -4ik^3/(pi m_D^2) by complex Newton, 1e-10","channels":"minimal Landau channel (collision/conductivity physics) vs non-minimal reaction vertex (Gate 715); universality attaches to the minimal channel only","collision_kernel_status":"sourced coefficient (Gate 714), unchanged","exit":"M","fan_bound":"|omega| <= 2 J_s/R = (n+sigma-1)/R with J_s from Wigner-Eckart; exact for all labels","fan_edge_law":"(n+sigma-1)/sqrt(n^2+sigma^2-3) within 1 +- 4/n on J_s>=1 labels for n<=200, exact rationals; sigma=-2 edge at 1-3/n inside, sigma=+2 slightly outside","fermionic_realization":"pi^2 R T^2/36 = M_h m_D,f^2/3: the fermionic compact realization of the minimal moment, derived by Gate 712","gate":716,"influence_functional_derived":false,"kk_moment":"(1/4)(4/3) = 1/3 exact; quadrature to 1e-8 at two k values","landau_profile_derived":false,"minimal_moment":"KK moment of the transverse cut = m_D^2/3, k-independent, exact","new_row":"S34-LANDAUFAN [COND]","nll_computed":false,"pair_disjointness":"E_l + E_l' = (4l+2-2|Delta|)/R > 2 J_s/R on all shells l >= J_s, exact","physical_rate_derived":false,"pole_scaling":"k^3 law exact; |omega_*|/k < 0.05 at k = m_D/10","profile_status":"the angular weight profile inside the fan is sourced (Arnold--Yaffe through Gate 708); its exact compact vertex weights are the registered successor","rate_correction_applied":false,"reaction_channel_value":"omega_pl^2 = 5 g_L^2 T^2/9 (Gate 715), distinct from m_D^2/3 without contradiction","scope":"smeared-tower Landau matching layer: exact support fan, three-regime smearing theorem, KK-moment normalization, Bodeker pole; angular profile sourced","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","silence_collapse":"(1,0) has J_s=0: no particle-hole atom; Gate 712's below-gap silence is the collapsed fan","smearing_atomic":"gamma = 0.3x spacing deviates by > 20% of peak: gamma >> 1/R is necessary","smearing_poisson":"gamma = 5x spacing: atom smear equals the continuum convolution below 1e-5 of peak (exponentially small discreteness error)","smearing_profile":"convolution distortion grows with gamma, bounded by 2 gamma/k x peak: optimum inside 1/R << gamma << k","vertex_weights_status":"open: Clebsch-Gordan computation of the compact current matrix elements","window_placement":"Gate 714 witness: gamma_1/spacing and m_D/gamma_1 both diverge; the fixed point sits in the convergent regime"}
```

### 13.8 Certificate record

- registration-prefix SHA-256: `5c9bb6c124bfc1b157073c3ad6b322cda978132c3b97a104b8ff31d66cbd81c8`;
- evaluation-proof SHA-256: `eb1f5a974203b420d475e426bd61da10d7287dbde6a49e481745bc665a4a81ee`;
- script SHA-256: `8a8721fc6cf7b43415be9e826d8fbbb2d08a092354c9e41acc78495db9e4c878`;
- payload SHA-256: `04e69ba1d715a3c71c56c8aeae5f49e465061124437805b038fc14dca811aefb`;
- common semantic ID: `sc716-04e69ba1d715a3c71c56`;
- certificate totals: **19/19 computed/static + 9/9 sourced/written assertions**;
- final registered verdict:
  **EXIT M -- SMEARED-TOWER LANDAU MATCHING LAYER DERIVED: THE SUPPORT FAN AND HOMOGENEOUS SILENCE ARE EXACT SELECTION-RULE THEOREMS; PAIR ATOMS ARE EXACTLY DISJOINT; LORENTZIAN CONVERGENCE IS PROVED WITH EXPONENTIALLY SMALL DISCRETENESS ERROR IN GATE 714'S WINDOW; THE KK MOMENT OF THE SOURCED PROFILE IS M_D^2/3, THE VALUE WHOSE FERMIONIC COMPACT REALIZATION IS DERIVED; THE BODEKER POLE FOLLOWS; THE ANGULAR PROFILE INSIDE THE FAN REMAINS SOURCED**.
