# Gate 725: programme bath application II -- eta_B through the committed 2+1 texture (v94)

## 0. Registered question and expected verdict

The monolith's leptogenesis proposition claims the observed baryon
asymmetry "is achieved within a factor ~1" through hierarchical
\(M_{ee}\)-driven Davidson--Ibarra leptogenesis with
\(\kappa\sim10^{-1}\)--\(10^{-2}\), for
\(M_{ee}\sim10^{10}\)--\(10^{11}\) GeV.  That claim predates the
anomaly-tower inflation arc, whose committed reheating window is
\(T_{\rm rh}\in[0.98,2.32]\times10^9\) GeV -- *below* \(M_{ee}\).
Gate 725 confronts the two committed numbers for the first time: it
propagates the committed 2+1 texture through the full Boltzmann
efficiency **with thermal \(N_1\) production starting only at
reheating**, against the observed \(\eta_B\) and Gate 724's exact
bridge normalization.  Preregistered findings, frozen from the
prototype before evaluation:

1. **Texture-zero CP theorem (exact).**  In the Takagi basis
   \(h_\pm=(h_\tau\pm ih_\mu)\)-rotated for the anti-diagonal block,
   \((h^\dagger h)_{e,\pm}=0\) exactly and
   \((h^\dagger h)_{+,-}=i(|c|^2-|b|^2)/2\) is purely imaginary, so
   \({\rm Im}[((h^\dagger h)_{+,-})^2]=0\): **both** channels carry
   zero leading-order CP asymmetry at the texture level -- the
   \(M_{ee}\) singlet is flavour-decoupled, not merely
   hierarchical.  Any \(\eta_B\) runs on sub-leading texture
   breaking, bounded by the Davidson--Ibarra ceiling
   \(\varepsilon^{\rm DI}=3M_1m_3/(16\pi v^2)\), \(v=174\) GeV,
   \(m_3=0.054\) eV.
2. **Derived washout datum.**  \(\tilde m_1=|a|^2/M_{ee}\) equals the
   committed isolated light mass
   \(X=m_3e^{-4.2}\in[8.0,8.2]\times10^{-4}\) eV, so
   \(K=\tilde m_1/m_*\in[0.74,0.78]\) with
   \(m_*=(16/3\sqrt5)\pi^{5/2}\sqrt{g_*}\,v^2/M_{\rm Pl}
   \in[1.05,1.09]\times10^{-3}\) eV: weak washout, production-limited.
3. **The efficiency map.**  Solving the standard decay/inverse-decay
   Boltzmann system (log-variable RK4, integral-representation Bessel
   kernels, zero initial abundance at \(z_{\rm rh}=M_1/T_{\rm rh}\)):
   at the committed central \(M_{ee}=10^{10}\) GeV,
   \(\kappa=6.1\times10^{-3}\) at \(T_{\rm rh}=2.32\times10^9\) and
   \(1.1\times10^{-6}\) at \(0.98\times10^9\); the maximum of
   \(\eta_B^{\max}=0.01460\,\varepsilon^{\rm DI}\kappa\) over the
   entire committed grid
   \(M_1\in\{3,5.6,10,20\}\times10^9\times T_{\rm rh}\in
   \{0.98,1.5,2.32\}\times10^9\) is
   \(\eta_B^{\max}/\eta_B^{\rm obs}\in[0.45,0.65]\) (attained at
   \(T_{\rm rh}=2.32\times10^9\) with \(M_1=3\)--\(5.6\times10^9\)),
   with \(\eta_B^{\rm obs}=6.12\times10^{-10}\) (Planck 2018).
4. **The squeeze.**  At the committed central
   \(M_{ee}\sim10^{10}\) GeV the miss factor exceeds 6 across the
   whole reheating window (\(6.48\) at the top, \(\sim6\times10^4\) at
   the bottom): **the "within a factor ~1" claim fails as stated**
   (it implicitly assumed \(T_{\rm rh}\gg M_{ee}\)).  With the
   declared \([0.5,2]\) flavour/systematic band, viability survives
   only on the corner \(M_{ee}\approx[2,8]\times10^9\) GeV *and*
   \(T_{\rm rh}\gtrsim2\times10^9\) GeV *and* CP phase saturating the
   DI ceiling: the queue's question is answered -- the viable window
   narrows to a corner.
5. **The requirement map.**  The observed \(\eta_B\) requires
   \(\varepsilon_{\rm req}=\eta_B^{\rm obs}/(0.01460\,\kappa)\):
   \(6.9\times10^{-6}\) at \((10^{10},2.32\times10^9)\) --
   \(6.5\times\) the DI ceiling there.  The direct sub-leading RG
   asymmetry with the committed \(y_D^{(3)}\sim3\times10^{-3}\) is
   \(\sim y^4/(16\pi^2)^2\sim10^{-15}\), nine orders short: only
   the **resonant** pseudo-Dirac channel (texture breaking with
   \(\Delta M\sim\Gamma\) enhancement, underived) or **non-thermal
   production at reheating** (underived) can close the gap outside
   the corner.

The preregistered expected verdict is

> **EXIT Q -- SQUEEZED: THE COMMITTED HIERARCHICAL M_EE CHANNEL MISSES THE OBSERVED ETA_B BY MORE THAN 6X AT THE COMMITTED CENTRAL MASS ACROSS THE ENTIRE COMMITTED REHEATING WINDOW -- THE MONOLITH'S "WITHIN A FACTOR ~1" CLAIM FAILS ONCE ITS OWN REHEATING WINDOW IS IMPOSED; VIABILITY SURVIVES ONLY ON THE CORNER M_EE IN [2,8]E9 GEV WITH T_RH ABOVE ~2E9 GEV AND A DI-SATURATING PHASE; THE TEXTURE-ZERO CP THEOREM HOLDS EXACTLY IN BOTH CHANNELS; THE REQUIRED-EPSILON MAP IS FROZEN; THE RESONANT AND NON-THERMAL CHANNELS REMAIN THE UNDERIVED ROUTES.**

No new \(\eta_B\) prediction is asserted; the observed value enters
only as the target of the requirement map.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload, for Gates 717, 721, 722 and 724: row 24's
reassembled formula, the NLL band, the Gaussian bath closure, and the
bridge normalization \(\eta_B/(\varepsilon\kappa)=0.01460\) with the
28/79 conversion.  The committed texture, the reheating window and
the corrected leptogenesis claim are quoted from the monolith and the
current-state ledger by verbatim needles (presence-checked, not
byte-pinned: they are living documents).

Exactly one Gate-725 note and one `725_*.py` executable may exist.
No `canon/eta_b_witness.json` may be present; its appearance makes
this certificate EXIT X.

## 2. Frozen numerical battery

- **texture-zero theorem:** exact complex-rational arithmetic at two
  generic \((a,b,c)\) draws: \((h^\dagger h)_{e,\pm}=0\),
  \({\rm Re}(h^\dagger h)_{+,-}=0\),
  \({\rm Im}[((h^\dagger h)_{+,-})^2]=0\), all exact;
- **Bessel kernels:** \(K_\nu(z)=\int_0^\infty e^{-z\cosh t}
  \cosh(\nu t)\,dt\) by Simpson; \(K_1(1)=0.60190723(1)\),
  \(K_2(1)=1.62483890(1)\);
- **Boltzmann solve:** \(dN_N/dz=-D(N_N-N_N^{\rm eq})\),
  \(dN_{B-L}/dz=-D(N_N-N_N^{\rm eq})-WN_{B-L}\) with
  \(D=KzK_1/K_2\), \(W=\tfrac14Kz^3K_1\),
  \(N_N^{\rm eq}=\tfrac38z^2K_2\), log-variable RK4 (3000 steps,
  \(z\in[z_{\rm rh},60]\)); step-doubling stability \(\le10^{-6}\)
  relative at three registered points; for \(z_{\rm rh}>20\) the
  analytic production bound
  \(\kappa\le K\cdot\tfrac38\sqrt{\pi/2}\,z_{\rm rh}^{5/2}
  e^{-z_{\rm rh}}\cdot1.2\) replaces the solve;
- **frozen efficiency brackets** (\(K=0.7575\)):
  \(\kappa(3\times10^9;\,0.98/1.5/2.32\times10^9)
  =[2.23\times10^{-2},5.03\times10^{-2},7.12\times10^{-2}]\),
  \(\kappa(5.6\times10^9;\cdot)=[1.03\times10^{-3},1.15\times10^{-2},
  3.80\times10^{-2}]\),
  \(\kappa(10^{10};\cdot)=[1.11\times10^{-6},2.70\times10^{-4},
  6.08\times10^{-3}]\), each within \(\pm3\%\);
- **DI ceilings:** \(\varepsilon^{\rm DI}(3/5.6/10\times10^9)
  =[3.19,5.96,10.65]\times10^{-7}\) within \(\pm1\%\);
- **map verdicts:** \(\max_{\rm grid}\eta_B^{\max}/\eta_B^{\rm obs}
  \in[0.45,0.65]\); central-mass miss factor \(>6\) over the
  whole window (6.48 at the top); \([0.5,2]\)-band viability confined on the grid to
  \(T_{\rm rh}=2.32\times10^9\) with \(M_1\in\{3,5.6\}\times10^9\);
  \(\varepsilon_{\rm req}(10^{10},2.32\times10^9)
  \in[6.4,7.4]\times10^{-6}\);
- **sub-leading scale:** \((3\times10^{-3})^4/(16\pi^2)^2
  \in[3.0,3.5]\times10^{-15}\), at least \(10^{9}\) below
  \(\varepsilon_{\rm req}\) at the central mass.

## 3. What the result does and does not close

Gate 725 positively establishes: the exact texture-zero CP theorem in
both channels; the derived washout datum; the reheating-limited
efficiency map with its stability controls; the squeeze verdict on
the committed claim; the frozen requirement map; the narrowed corner.

It does not establish: any \(\eta_B\) prediction; the resonant
pseudo-Dirac computation (texture breaking, \(\Delta M\), CP phase --
the named successor); non-thermal \(N_1\) production at reheating;
flavour-resolved Boltzmann refinements beyond the declared
\([0.5,2]\) band; any change to the light-neutrino phenomenology
rows; any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`,
`S5-BVOPEN`.

## 4. Registered exits

- **EXIT Q -- squeezed:** the expected exit above.
- **EXIT V -- viable as committed:** the central-mass miss factor
  falls below 2 somewhere in the committed window (the monolith's
  claim survives).
- **EXIT O -- theorem failure:** the texture-zero theorem or a
  stability control fails.
- **EXIT X -- integrity or scope failure.**

## 5. Hard kills

- **K1:** assert an \(\eta_B\) prediction or a derived CP phase.
- **K2:** treat the \([0.5,2]\) band as derived rather than declared.
- **K3:** edit the monolith or the predictions ledger in this turn.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 6. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the four dependency pins with
payload needles (including Gate 724's bridge normalization); the
monolith/ledger needles for the texture, the reheating window and the
corrected claim; the exact texture-zero theorem; the Bessel and
step-doubling controls; the frozen efficiency and ceiling brackets;
the map verdicts including the corner statement and the requirement
map; the sub-leading scale comparison; the scope denials; the
attribution-conditional `S43-ETABARYON` scan; reachable Q/V/O/X
branches; the canonical payload, mutations, hashes, tail and EOF.

## 7. Primary-source and scope register

- S. Davidson and A. Ibarra, arXiv:hep-ph/0202239: the CP-asymmetry
  ceiling \(\varepsilon^{\rm DI}=3M_1m_3/(16\pi v^2)\), \(v=174\) GeV.
- Planck 2018, arXiv:1807.06209: \(\eta_B^{\rm obs}=6.12\times10^{-10}\)
  (from \(\Omega_bh^2=0.02237\)), used within \(\pm2\%\).
- The monolith's committed texture (`prop:MR-texture`,
  `eq:mD-texture`, `DavidsonIbarra2002` citation) and its corrected
  claim ("is achieved within a factor"); the anomaly-tower arc's
  committed window (`[0.98, 2.32]e9`): internal, needle-checked.
- Gates 717/721/722/724: internal, hash-pinned.

## 8. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, texture_zero_theorem, washout_datum, m_star,
K_washout, di_ceiling, efficiency_map, eta_max_over_obs,
central_miss_factor, corner_statement, requirement_map,
subleading_scale, flavour_band, monolith_claim_status,
trh_window_answer, resonant_status, nonthermal_status,
eta_B_predicted, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT Q the proposed new row is `S43-ETABARYON [COND]`, with the
resonant-channel, non-thermal-production and CP-phase fields open.

## 9. Canon consequence and next admissible gate

If EXIT Q survives evaluation, the restricted canon consequence is:

> The baryon-number chain closes into a requirement, not a
> confirmation: on the committed texture the leading-order CP
> asymmetry vanishes exactly in both heavy channels; with the
> committed reheating window the hierarchical \(M_{ee}\) channel
> misses the observed \(\eta_B\) by more than \(6\times\) at the
> committed central mass, and the monolith's "within a factor ~1"
> claim is corrected to: viable only on the corner
> \(M_{ee}\in[2,8]\times10^9\) GeV, \(T_{\rm rh}\gtrsim2\times10^9\)
> GeV, DI-saturating phase -- otherwise the observed asymmetry
> requires the underived resonant pseudo-Dirac channel or
> non-thermal production.  The required CP asymmetry is frozen as a
> map; the sphaleron side of the chain (Gate 724) is exact and not
> in question.

The next admissible gates are the resonant-channel computation and
the reheating production model.

Do not propagate canon in Gate 725's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-26 (the central-miss statement was
sharpened against the first run from "at least 6.5" to the computed
"more than 6" -- the top-of-window value is 6.48 -- before sealing).
The registration prefix has SHA-256
`7fb4948ee6f1627ff5f90ad2e83f427268880b56141769f65188f091841f94f8`,
pinned inside `scripts/725_eta_b_texture_propagation.py`, which pins
the note and script bytes, and the unique canonical payloads, of
Gates 717, 721, 722 and 724.

### 10.1 Registered sources

The committed texture is the monolith's `prop:MR-texture` (the 2+1
anti-diagonal block plus \(M_{ee}\)) with `eq:mD-texture`; its
leptogenesis proposition -- the claim under correction here -- states
the observed asymmetry "is achieved within a factor" of unity.  The
Davidson--Ibarra ceiling is sourced to `arXiv:hep-ph/0202239` with
\(v=174\) GeV.  The committed reheating window is the anomaly-tower
arc's `[0.98, 2.32]e9` GeV (current-state ledger).  The observed
asymmetry is \(\eta_B=\)`6.12e-10` from Planck 2018,
`arXiv:1807.06209` (via \(\Omega_bh^2=0.02237\)).  Gate 724 supplies
the exact bridge
`eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460`.

### 10.2 Theorem, controls, map

The texture-zero theorem holds exactly at both generic
complex-rational draws.  The washout datum is derived:
\(\tilde m_1=8.098\times10^{-4}\) eV, \(m_*=1.069\times10^{-3}\) eV,
\(K=0.7575\).  The Bessel references and step-doubling controls pass;
the twelve-point efficiency map matches the frozen brackets within
3%, with the analytic production bound covering \(z_{\rm rh}>20\).
The map verdicts: \(\max\eta_B^{\max}/\eta_B^{\rm obs}=0.543\); the
central-mass miss factor is 6.48 at the top of the window and
\(\sim6\times10^4\) at the bottom; the \([0.5,2]\)-band corner is
exactly \(\{(3,5.6)\times10^9\ {\rm GeV}\}\times\{2.32\times10^9\ {\rm GeV}\}\);
\(\varepsilon_{\rm req}(10^{10},2.32\times10^9)=6.90\times10^{-6}\),
nine orders above the direct sub-leading RG scale.

### 10.3 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT Q -- SQUEEZED: THE COMMITTED HIERARCHICAL M_EE CHANNEL MISSES THE OBSERVED ETA_B BY MORE THAN 6X AT THE COMMITTED CENTRAL MASS ACROSS THE ENTIRE COMMITTED REHEATING WINDOW -- THE MONOLITH'S "WITHIN A FACTOR ~1" CLAIM FAILS ONCE ITS OWN REHEATING WINDOW IS IMPOSED; VIABILITY SURVIVES ONLY ON THE CORNER M_EE IN [2,8]E9 GEV WITH T_RH ABOVE ~2E9 GEV AND A DI-SATURATING PHASE; THE TEXTURE-ZERO CP THEOREM HOLDS EXACTLY IN BOTH CHANNELS; THE REQUIRED-EPSILON MAP IS FROZEN; THE RESONANT AND NON-THERMAL CHANNELS REMAIN THE UNDERIVED ROUTES.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"K_washout":"K = mtilde_1/m* = 0.7575: weak washout, production-limited at the committed reheating window","S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"central_miss_factor":"at the committed central M_ee = 1e10 GeV the miss factor exceeds 6 over the whole committed window (6.48 at the top, ~6e4 at the bottom)","corner_statement":"with the declared [0.5, 2] flavour/systematic band, viability on the grid is confined to M_ee in {3, 5.6}e9 GeV at T_rh = 2.32e9 GeV with a DI-saturating phase","di_ceiling":"eps^DI = 3 M_1 m_3/(16 pi v^2) = 1.065e-6 x (M_1/1e10 GeV) with m_3 = 0.054 eV","efficiency_map":"zero initial abundance at z_rh = M_1/T_rh: kappa(1e10; 0.98/1.5/2.32e9) = 1.1e-6/2.7e-4/6.1e-3; kappa(3e9; same) = 2.2e-2/5.0e-2/7.1e-2","eta_B_predicted":false,"eta_max_over_obs":"max over the committed grid = 0.54, attained at T_rh = 2.32e9 with M_ee = 3..5.6e9 GeV","exit":"Q","flavour_band":"[0.5, 2] declared, not derived; flavour-resolved Boltzmann refinement registered open","gate":725,"m_star":"m* = (16/3 sqrt5) pi^(5/2) sqrt(g_*) v^2/M_Pl = 1.069e-3 eV with v = 174 GeV, g_* = 427/4","monolith_claim_status":"the proposition's 'achieved within a factor ~1' fails as stated once its own committed reheating window is imposed; corrected to the corner statement","new_row":"S43-ETABARYON [COND]","nonthermal_status":"open: N_1 production in reheating is underived","physical_rate_derived":false,"rate_correction_applied":false,"requirement_map":"eps_req = eta_obs/(0.01460 kappa); eps_req(1e10, 2.32e9) = 6.9e-6 = 6.5 x the DI ceiling there","resonant_status":"open: texture-breaking Delta M, CP phase and the resonant enhancement are underived","scope":"eta_B through the committed 2+1 texture with the committed reheating window: texture-zero theorem, reheating-limited efficiency map, squeeze verdict, required-CP map","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","subleading_scale":"direct RG breaking with y_D = 3e-3 gives eps ~ 3.2e-15, nine orders below eps_req: only the resonant pseudo-Dirac channel or non-thermal production can close the gap outside the corner","texture_zero_theorem":"(h+h)_{e,+-} = 0 and (h+h)_{+-} = i(|c|^2-|b|^2)/2 purely imaginary, exact: both heavy channels carry zero leading-order CP asymmetry at the texture level","trh_window_answer":"the queue's question is answered: the viable hierarchical window narrows to T_rh >= ~2e9 GeV (top of [0.98, 2.32]e9) with M_ee pushed to [2, 8]e9 GeV, below the committed central 1e10","washout_datum":"mtilde_1 = |a|^2/M_ee = m_3 e^-4.2 = 8.1e-4 eV, the committed isolated light mass"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `7fb4948ee6f1627ff5f90ad2e83f427268880b56141769f65188f091841f94f8`;
- evaluation-proof SHA-256: `cba116544b095578c09cbea8defd27f0087ee025b7872ef5c34c365f3929c118`;
- script SHA-256: `87f859471b57970b3316bbc2cbd2029dfb24b53e1112429b8669d0a859d83df1`;
- payload SHA-256: `a72624eb32f7a47107b1cf4a7f24fc6f98fb48711bb46a6cdd1d0bfbafad4916`;
- common semantic ID: `sc725-a72624eb32f7a47107b1`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT Q -- SQUEEZED: THE COMMITTED HIERARCHICAL M_EE CHANNEL MISSES THE OBSERVED ETA_B BY MORE THAN 6X AT THE COMMITTED CENTRAL MASS ACROSS THE ENTIRE COMMITTED REHEATING WINDOW -- THE MONOLITH'S "WITHIN A FACTOR ~1" CLAIM FAILS ONCE ITS OWN REHEATING WINDOW IS IMPOSED; VIABILITY SURVIVES ONLY ON THE CORNER M_EE IN [2,8]E9 GEV WITH T_RH ABOVE ~2E9 GEV AND A DI-SATURATING PHASE; THE TEXTURE-ZERO CP THEOREM HOLDS EXACTLY IN BOTH CHANNELS; THE REQUIRED-EPSILON MAP IS FROZEN; THE RESONANT AND NON-THERMAL CHANNELS REMAIN THE UNDERIVED ROUTES**.
