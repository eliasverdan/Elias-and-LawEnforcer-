# Gate 724: programme bath application I -- the sphaleron--baryon bridge (v94)

## 0. Registered question and expected verdict

Gates 706--722 derived the compact sphaleron bath and its conditional
rate on the Gate-604 benchmark.  Gate 724 asks the connection
question: **does the programme's electroweak sector convert a lepton
asymmetry into the observed baryon-number channel in the standard
way**, with every derivable ingredient derived exactly and every
sourced ingredient pinned?  Four pillars, all preregistered:

1. **Conversion factor.**  In the symmetric-phase plasma with the
   programme's derived content -- \(N_f=3\) generations, one light
   Higgs doublet, standard hypercharges, conformal desert below
   \(M_{\rm KK}\) -- the equilibrium chemical-potential system gives
   exactly

\[
 \boxed{{B\over B-L}={8N_f+4N_H\over22N_f+13N_H}
 \;\xrightarrow{N_f=3,\,N_H=1}\;{28\over79}} ,
\]

   by exact linear algebra, matching Harvey--Turner.
2. **Anomaly bookkeeping.**  \(SU(2)_L^2\times(B{-}L)\) is exactly
   anomaly-free on the derived content ( \(3\cdot\tfrac13-1=0\) per
   generation); \(B{+}L\) carries coefficient \(2N_f\); each unit of
   Chern--Simons number moves \(\Delta B=\Delta L=N_f\).
3. **Orbit-integer theorem.**  On the compact benchmark each
   transition carries Gate 711's \(\Delta CS=1/24\); a full
   \(T^*\)-deck orbit of 24 elementary transitions carries exactly
   \(\Delta CS=1\), \(\Delta B=3\), \(\Delta(B{-}L)=0\).  The
   fractional single-transition spectral flow is *not* asserted as an
   integer fermion-number jump; its equivariant index/eta completion
   is a registered successor.
4. **Equilibrium window.**  With the sourced lattice rate
   \(\Gamma/T^4=(18\pm3)\,\alpha_W^5\) and freeze-out
   \(T_*=(131.7\pm2.3)\) GeV, sphaleron processes are in equilibrium
   over the entire span from \(T_*\) up to the committed reheating
   window \(T_{\rm rh}\in[0.98,2.32]\times10^9\) GeV (the
   anomaly-tower inflation arc), with the equilibration ceiling near
   \(5.7\times10^{11}\) GeV far above it: any \(B{-}L\) asymmetry
   present after reheating is processed to baryons with the factor
   \(28/79\).

The preregistered expected verdict is

> **EXIT H -- BRIDGE ESTABLISHED: THE PROGRAMME'S ELECTROWEAK SECTOR CONVERTS B-L TO BARYON NUMBER WITH THE EXACT FACTOR 28/79; B-L IS EXACTLY ANOMALY-FREE AND B+L ANOMALOUS WITH COEFFICIENT 2N_F ON THE DERIVED CONTENT; THE COMPACT BENCHMARK'S DELTA-CS = 1/24 TRANSITIONS CARRY INTEGER BARYON NUMBER PER 24-FOLD DECK ORBIT; AND SPHALERONS ARE IN EQUILIBRIUM FROM THE COMMITTED REHEATING WINDOW DOWN TO THE SOURCED FREEZE-OUT -- EVERY LEPTOGENESIS B-L UNIT BECOMES 28/79 OF A BARYON UNIT.**

No eta_B is computed (Gate 725's scope); no physical rate is derived.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload, for Gates 711, 717, 721 and 722: Gate 711's
\(\Delta CS=1/24\) and assembly; Gate 717's reassembled row-24
formula and scaling theorem; Gate 721's NLL band transmission; Gate
722's Gaussian kernel and sourced-content statement.

Exactly one Gate-724 note and one `724_*.py` executable may exist.
The executable must read and hash, but never import or execute,
upstream scripts.  No `canon/sphaleron_bridge_witness.json` may be
present; its appearance makes this certificate EXIT X.

## 2. Frozen conversion arithmetic

All chemical-potential arithmetic is exact `Fraction` linear algebra.
Unknowns \((\mu_q,\mu_u,\mu_d,\mu_l,\mu_e,\mu_H)\); constraints:
up-Yukawa \(\mu_u=\mu_q+\mu_H\), down-Yukawa \(\mu_d=\mu_q-\mu_H\),
lepton-Yukawa \(\mu_e=\mu_l-\mu_H\), electroweak sphaleron
\(3\mu_q+\mu_l=0\), hypercharge neutrality
\(\mu_q+2\mu_u-\mu_d-\mu_l-\mu_e+(2N_H/N_f)\mu_H=0\); densities
\(B\propto N_f(2\mu_q+\mu_u+\mu_d)\), \(L\propto N_f(2\mu_l+\mu_e)\).

- the solved ratio equals \((8N_f{+}4N_H)/(22N_f{+}13N_H)\) exactly
  for \((N_f,N_H)\in\{(3,1),(2,1),(3,2),(1,1)\}\), and equals
  \(28/79\) at the derived \((3,1)\);
- the QCD-sphaleron condition \(2\mu_q-\mu_u-\mu_d=0\) holds
  identically after the Yukawa substitutions;
- the linear system has a one-dimensional solution space (rank 5 in
  six unknowns), so the ratio is normalization-free.

## 3. Frozen anomaly, orbit and window battery

- **anomaly:** per generation, \(SU(2)_L^2(B{-}L)\):
  \(3\cdot\tfrac13+(-1)=0\) exactly; \(SU(2)_L^2(B{+}L)\):
  \(3\cdot\tfrac13+1=2\); \(\Delta B=\Delta L=N_f\,\Delta N_{CS}\);
- **orbit:** \(24\times\tfrac1{24}=1\) exactly; per deck orbit
  \(\Delta B=3\), \(\Delta L=3\), \(\Delta(B{-}L)=0\); the
  single-transition flow \(N_f/24=1/8\) is flagged as
  boundary-sector bookkeeping, not an integer fermion jump;
- **statistics:** \(g_*=427/4\) exactly from the content table
  (28 bosonic + \(\tfrac78\times90\) fermionic);
  \(g_{*s,0}=43/11\); \(s/n_\gamma|_0=\pi^4g_{*s,0}/(45\zeta(3))
  \in[7.035,7.043]\) with \(\zeta(3)\) summed to \(10^{-12}\);
- **bridge normalization:** with
  \(n_N^{\rm eq}/s=(135\zeta(3)/(4\pi^4g_*))\cdot2\cdot\tfrac34\),
  the composed factor
  \(\eta_B/(\varepsilon\kappa)=(28/79)\,(n_N^{\rm eq}/s)\,(s/n_\gamma|_0)
  \in[0.0144,0.0148]\) (central 0.01460);
- **window:** with \(\alpha_W=\alpha_{\rm em}(M_Z)/\sin^2\theta_W\)
  (central 0.03380 from \(1/127.95\) and \(0.23122\)), and
  \(H=\sqrt{8\pi^3g_*/90}\,T^2/M_{\rm Pl}\),
  \(M_{\rm Pl}=1.220890\times10^{19}\) GeV:
  \(\Gamma/(T^3H)\ge10^9\) at \(T_*=131.7\) GeV and \(\ge100\) at
  \(T_{\rm rh}^{\max}=2.32\times10^9\) GeV even in the worst case
  (rate coefficient 15, \(\alpha_W=0.030\)); the ratio is monotone
  decreasing in \(T\) and crosses unity at the equilibration ceiling
  in \([5.0,6.0]\times10^{11}\) GeV, more than \(200\times\) above
  the reheating window.

## 4. What the result does and does not close

Gate 724 positively establishes: the exact conversion factor on the
derived content; exact anomaly and deck-orbit bookkeeping; the
equilibrium statement that connects the committed reheating window to
the sourced freeze-out; the composed bridge normalization
\(\eta_B/(\varepsilon\kappa)\).

It does not establish: any value of \(\eta_B\), the CP asymmetry or
the washout factor (Gate 725's scope); the equivariant index of a
single \(1/24\) transition; any physical sphaleron rate at the
electroweak epoch beyond the sourced lattice values -- row 24's
compact formula lives in the benchmark window \(y=g^2TR\ll1\) and is
*not* applied to the cosmological plasma; any change to
`S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 5. Registered exits

- **EXIT H -- bridge established:** the expected exit above.
- **EXIT N -- arithmetic failure:** a conversion, anomaly or
  normalization identity fails.
- **EXIT O -- window obstruction:** the equilibrium inequalities fail
  inside the committed window.
- **EXIT X -- integrity or scope failure.**

## 6. Hard kills

- **K1:** compute or quote an \(\eta_B\) value.
- **K2:** apply row 24's compact formula to the cosmological plasma.
- **K3:** claim an integer fermion jump for a single \(1/24\)
  transition.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 7. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the four dependency pins with
payload needles; the exact chemical-potential solve at four
\((N_f,N_H)\) pairs with the rank statement; the exact anomaly and
orbit arithmetic; the exact \(g_*\) and entropy factors with the
composed bridge normalization; the window inequalities at both ends
with worst-case parameters and the ceiling bracket; the scope
denials; the attribution-conditional `S41-SPHBRIDGE` scan; reachable
H/N/O/X branches; the canonical payload, mutations, hashes, tail and
EOF.

## 8. Primary-source and scope register

- J. A. Harvey and M. S. Turner, Phys. Rev. D 42, 3344 (1990):
  the conversion formula `B = (8 N_f + 4 N_H)/(22 N_f + 13 N_H) (B-L)`,
  reproduced here by exact linear algebra.
- M. D'Onofrio, K. Rummukainen and A. Tranberg, arXiv:1404.3565,
  Phys. Rev. Lett. 113, 141602 (2014): the lattice sphaleron rate
  `Gamma/T^4 = (18 +- 3) alpha_W^5` and freeze-out
  `T_* = (131.7 +- 2.3) GeV`.
- PDG world averages: `sin^2 theta_W(M_Z) = 0.23122` and
  `alpha_em(M_Z)^-1 = 127.95` (five-flavour MS-bar), used only
  through the frozen worst-case band \(\alpha_W\in[0.030,0.035]\).
- Gates 711/717/721/722: internal.  The reheating window
  \(T_{\rm rh}\in[0.98,2.32]\times10^9\) GeV is the committed
  anomaly-tower inflation arc output (sc.485), quoted as a canon
  input.

## 9. Canonical payload contract and canon consequence

The unique canonical JSON object must record at least:

```text
gate, exit, scope, conversion_factor, conversion_general,
qcd_sphaleron_check, rank_statement, anomaly_BL, anomaly_BpL,
delta_B_per_CS, orbit_theorem, single_transition_status, g_star,
entropy_ratio_today, bridge_normalization, window_low, window_high,
window_worst_case, equilibration_ceiling, compact_formula_scope,
eta_B_computed, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT H the proposed new row is `S41-SPHBRIDGE [COND]`, with the
\(\eta_B\), CP-asymmetry and washout fields open.

If EXIT H survives evaluation, the restricted canon consequence is:

> The bath programme connects to baryon number: on the programme's
> derived content the electroweak sector converts \(B{-}L\) to
> baryons with exactly \(28/79\); the compact benchmark's
> \(\Delta CS=1/24\) transitions carry integer baryon number per
> 24-fold deck orbit; and sphalerons are in equilibrium from the
> committed reheating window down to the sourced freeze-out.  The
> single missing number of the baryon chain is the \(B{-}L\)
> asymmetry itself -- Gate 725's scope.

The next admissible gate is the \(\eta_B\) propagation through the
committed 2+1 texture (Gate 725).

Do not propagate canon in Gate 724's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-26.  The registration prefix has SHA-256
`389fee12e2e8988eff3d9d510dab19061b002a926736092b9ef2786f91c53d1f`,
pinned inside `scripts/724_sphaleron_baryon_bridge.py`, which pins the
note and script bytes, and the unique canonical payloads, of Gates
711, 717, 721 and 722.

### 10.1 Registered sources

The conversion formula
`B = (8 N_f + 4 N_H)/(22 N_f + 13 N_H) (B-L)` (Harvey--Turner,
Phys. Rev. D 42, 3344 (1990)) is reproduced here by exact linear
algebra, not imported.  The lattice inputs are
`Gamma/T^4 = (18 +- 3) alpha_W^5` and `T_* = (131.7 +- 2.3) GeV`
(D'Onofrio--Rummukainen--Tranberg, arXiv:1404.3565).  The electroweak
inputs are `sin^2 theta_W(M_Z) = 0.23122` and
`alpha_em(M_Z)^-1 = 127.95` (PDG), used only through the frozen
worst-case band.  Internally, Gate 711 supplies `Delta CS=1/24`;
Gate 717 the scaling theorem
(`sigma_L enters Gate 711's assembly only through lambda_B`); Gate
722 the Gaussian closure with `no third parameter`.

### 10.2 Conversion, anomaly, orbit, statistics

The exact chemical-potential solve gives \(B/(B{-}L)=28/79\) at the
derived \((N_f,N_H)=(3,1)\) and matches the general formula at all
four registered pairs; the QCD-sphaleron combination vanishes
identically and the constraint rank is 5 in six unknowns.
\(SU(2)_L^2(B{-}L)=0\) and \(SU(2)_L^2(B{+}L)=2\) per generation,
exactly; a full 24-fold deck orbit carries \(\Delta CS=1\),
\(\Delta B=\Delta L=3\), \(\Delta(B{-}L)=0\), with the
single-transition \(1/8\) flow flagged as boundary-sector
bookkeeping.  \(g_*=427/4\) exactly; \(s/n_\gamma|_0=7.039\); the
composed bridge normalization is
\(\eta_B/(\varepsilon\kappa)=0.01460\in[0.0144,0.0148]\).

### 10.3 Equilibrium window

\(\Gamma/(T^3H)=4.3\times10^9\) at the sourced freeze-out and \(112\)
at \(T_{\rm rh}^{\max}=2.32\times10^9\) GeV in the worst case
(coefficient 15, \(\alpha_W=0.030\)); the ratio is monotone and
crosses unity at \(5.65\times10^{11}\) GeV -- the whole committed
reheating window sits deep inside the equilibrium regime, 244 times
below the ceiling at the central values.

### 10.4 Verdict

All fourteen computed/static checks and six sourced/written
assertions pass.  The evidence state selects

> **EXIT H -- BRIDGE ESTABLISHED: THE PROGRAMME'S ELECTROWEAK SECTOR CONVERTS B-L TO BARYON NUMBER WITH THE EXACT FACTOR 28/79; B-L IS EXACTLY ANOMALY-FREE AND B+L ANOMALOUS WITH COEFFICIENT 2N_F ON THE DERIVED CONTENT; THE COMPACT BENCHMARK'S DELTA-CS = 1/24 TRANSITIONS CARRY INTEGER BARYON NUMBER PER 24-FOLD DECK ORBIT; AND SPHALERONS ARE IN EQUILIBRIUM FROM THE COMMITTED REHEATING WINDOW DOWN TO THE SOURCED FREEZE-OUT -- EVERY LEPTOGENESIS B-L UNIT BECOMES 28/79 OF A BARYON UNIT.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"anomaly_BL":"SU(2)_L^2 x (B-L) = 3 x 1/3 - 1 = 0 per generation, exact: B-L is conserved by sphalerons","anomaly_BpL":"SU(2)_L^2 x (B+L) = 2 per generation; Delta B = Delta L = N_f Delta N_CS","bridge_normalization":"eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460, frozen bracket [0.0144, 0.0148]","compact_formula_scope":"row 24's compact formula lives in the benchmark window y = g^2 T R << 1 and is not applied to the cosmological plasma; the cosmic-epoch rate is the sourced lattice value","conversion_factor":"B/(B-L) = 28/79 exactly at (N_f, N_H) = (3, 1), by exact chemical-potential linear algebra on the derived content","conversion_general":"(8 N_f + 4 N_H)/(22 N_f + 13 N_H), verified by exact solve at (3,1), (2,1), (3,2), (1,1); matches Harvey--Turner","delta_B_per_CS":"3 per unit Chern--Simons number on the derived three-generation content","entropy_ratio_today":"s/n_gamma|_0 = pi^4 g_{*s,0}/(45 zeta(3)) = 7.039 with g_{*s,0} = 43/11","equilibration_ceiling":"Gamma/(T^3 H) = 1 at T in [5.0e11, 6.0e11] GeV, more than 200x above the committed reheating window","eta_B_computed":false,"exit":"H","g_star":"427/4 exactly from the derived content table (28 bosonic + 7/8 x 90 fermionic)","gate":724,"new_row":"S41-SPHBRIDGE [COND]","orbit_theorem":"24 x 1/24 = 1: a full T*-deck orbit carries Delta CS = 1, Delta B = 3, Delta L = 3, Delta(B-L) = 0","physical_rate_derived":false,"qcd_sphaleron_check":"2 mu_q - mu_u - mu_d = 0 identically after the Yukawa substitutions","rank_statement":"the five constraints have rank 5 in six unknowns: one-dimensional solution space, ratio normalization-free","rate_correction_applied":false,"scope":"sphaleron--baryon bridge: exact conversion factor, anomaly and deck-orbit bookkeeping, equilibrium window from the committed reheating range to the sourced freeze-out","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","single_transition_status":"N_f/24 = 1/8 per elementary transition: boundary-sector bookkeeping; the equivariant index/eta completion is a registered successor, no integer fermion jump asserted","window_high":"Gamma/(T^3 H) >= 100 at T_rh^max = 2.32e9 GeV","window_low":"Gamma/(T^3 H) >= 1e9 at the sourced freeze-out T_* = 131.7 GeV","window_worst_case":"rate coefficient 15 and alpha_W = 0.030: the high-end inequality still holds"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `389fee12e2e8988eff3d9d510dab19061b002a926736092b9ef2786f91c53d1f`;
- evaluation-proof SHA-256: `3e751d54a512e7fce79e18c74b6878e8c7d311dab85c5c3df5bd9d7e74680c8e`;
- script SHA-256: `cd875bfb238ab099f36eff2c18e3d4abf8a23313fcd156ea816eac1817475e54`;
- payload SHA-256: `8cb850a80d0c1bab1fea41d128be8a08472d89e3d993a2cf3693ec6c6471e3a5`;
- common semantic ID: `sc724-8cb850a80d0c1bab1fea`;
- certificate totals: **14/14 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT H -- BRIDGE ESTABLISHED: THE PROGRAMME'S ELECTROWEAK SECTOR CONVERTS B-L TO BARYON NUMBER WITH THE EXACT FACTOR 28/79; B-L IS EXACTLY ANOMALY-FREE AND B+L ANOMALOUS WITH COEFFICIENT 2N_F ON THE DERIVED CONTENT; THE COMPACT BENCHMARK'S DELTA-CS = 1/24 TRANSITIONS CARRY INTEGER BARYON NUMBER PER 24-FOLD DECK ORBIT; AND SPHALERONS ARE IN EQUILIBRIUM FROM THE COMMITTED REHEATING WINDOW DOWN TO THE SOURCED FREEZE-OUT -- EVERY LEPTOGENESIS B-L UNIT BECOMES 28/79 OF A BARYON UNIT**.
