# The fourteen-direction idea and the SO(10) proton-decay check (9 Oct 2026)

*Exploratory.*
- *Section A records the chat analysis of 9 Oct.*
- *Section B is a quantitative kill test, run at the user's request ("yes, run that check now"). Its parts B0 and B1
  were written before any computation.*
- *Scripts and their `*_run1_output.txt` logs sit next to this note.*
- *Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

## A. The fourteen-direction idea (summary of the 9 Oct analysis)

**The arena.**
- The total space of the metric bundle has fourteen directions: (1,3) + (6,4) = (7,7).
- Its Majorana-Weyl 64 is (2,16) + (2bar,16bar): one family, with a spacetime spinor index of its own.
- This is the only arena that has both. The IKKT test (`../ikkt_2026-10/NOTE.md`) showed that with ten directions
  the two su(2) factors are spent on spacetime.

**Three versions with the fibre's own signs, all blocked:**
1. **A physical 14-dimensional spacetime** (Phase I's Y14). Extra time-like directions, a non-compact fibre with
   continuous spectrum, and no Lorentzian spectral trace.
2. **One connection for SO(7,7)** (Chamseddine-Mukhanov), tested on 27 Sep
   (`../../RESULTS_2026-09-27_cm_enlarged_tangent_group.md`).
   - The gauge form is (21+, 24-), and the two Pati-Salam halves have opposite norm.
   - It is healthy only with a majorant. It does give g4 = gL = gR.
3. **A 14-matrix model.** There is no supersymmetry beyond ten directions, the four negative directions give ghost
   scalars, and nothing separates 4 + 10. *13 Nov: tested (Test M14, `../upstream_frameworks_check_2026-11-13/NOTE.md` §7; refereed once): CLOSED (computed). For one Majorana–Weyl 64 the Yang–Mills fermion term vanishes identically (C Γ_A is antisymmetric on a Weyl half for n ≡ 6 mod 8), which sharpens "no supersymmetry". The wrong-sign internal scalars are the six that share time's sign, not four. The centraliser so(6,4) is a global symmetry, not a gauge one.*

**The healthy cousin.**
- Signature (11,3): Nesti-Percacci (arXiv:0909.4537), Krasnov (arXiv:2104.01786).
- Compact internal SO(10), and one generation with Lorentz spin in one real 64.
- Ghost-free, but the internal group is SO(10), not Pati-Salam.

**The one role the bundle keeps: gravity's DeWitt signature could set how SO(10) breaks.**
- A symmetric-tensor field (the 54) whose pattern is the DeWitt form, soldered to the internal 10, breaks SO(10):
  - to SO(6) x SO(4) for lambda < -1/4, where the form is (6,4);
  - to SO(7) x SO(3) for lambda > -1/4, where it is (7,3).
- Caveats:
  - only a Lorentz-scalar composite avoids locking the internal group to Lorentz, which is the identified reading;
  - the vacuum datum D5 is still not derived.

**The decisive phenomenological condition.**
- This is an SO(10) GUT with X/Y vectors at the scale M_U where g4 = gL = gR.
- With this programme's content, M_U ~ 1-2.5 x 10^15 GeV.
- There the 7 Oct estimate gives tau(p -> e+ pi0) ~ 10^32-10^33 yr, against Super-K's > 2.4 x 10^34 yr. Hence section B.

## B. Kill test: can bundle-consistent content raise M_U above the proton-decay bound?

### B0. Question, set-up and rule (written before computing)

**Question.** Take the content the bundle allows between m_R and M_U: tensorial Pati-Salam scalars only (the spin-PS
global form), left-right symmetric, three families. Add at most minimal declared extras. Does the SO(10) unification
scale M_U (g4 = gL = gR) reach the proton-decay bound?

**Set-up.**
- SM running at two loops (`scripts/pt_engine.py`, unchanged; Buttazzo inputs at M_t) up to m_R.
- m_R from the tree-level parity matching 1/g1^2 = (3/5)/g2^2 + (2/5)/g3^2, with gR = gL.
- Pati-Salam gauge running at two loops above m_R, with the engine's general coefficient formula, extended by the
  (20',1,1) entry: dim 20, T = 8, C2 = 6. y_t runs at one loop and y_nu = 0.
- All listed states sit at m_R. No threshold corrections at m_R or M_U. M_X = M_U.

**Contents.** Multiplets are complex unless marked real.

| label | content |
|---|---|
| K0 | gauge + 3 families only (reference) |
| K1 | (1,2,2) + (10,1,3) + (10,3,1): the left-right triplet content |
| K2 | (1,2,2) + (15,2,2) + (10,1,3) + (10,3,1) + 2(6,1,1): the full menu Sym^2(16) with parity (MENU-LR) |
| K3 | K1 + (15,2,2) |

Declared extras, each added to K1 and to K2:

| label | extra |
|---|---|
| X1 | (15,1,1) real |
| X2 | (15,1,1) complex |
| X3 | (20',1,1) real, a component of the 54 |
| X4 | (1,3,3) real, a component of the 54 |
| X5 | X3 + X4, the 54's non-Goldstone components |
| X6 | X1 + X3 |

**The bound.** M_* solves tau(M_*, alpha_U) = 2.4 x 10^34 yr with the 7 Oct formula: one SU(5)-type operator pair,
alpha_H = 0.0144 GeV^3, A_R = 2.5, (1+D+F) = 2.267. This gives M_* ~ 4.7 x 10^15 GeV at alpha_U = 1/40.

**Labels per content.**
- **CLEARS** if M_U >= 2 M_*. The factor 2 leaves room for SO(10)'s extra X' vectors, matrix elements and thresholds.
- **MARGINAL** if M_* <= M_U < 2 M_*.
- **EXCLUDED** if M_U < M_*.
- **NONPERTURBATIVE** if a gauge coupling exceeds sqrt(4 pi) below M_U, or there is no crossing below Mbar_Pl.

**Verdict.**
- **KILLED** if every content in K0-K3 and every K1/K2 + X is EXCLUDED or NONPERTURBATIVE.
- **SURVIVES-WITH-EXTRAS** if no K0-K3 passes but some K + X is MARGINAL or CLEARS.
- **SURVIVES** if some K0-K3 is MARGINAL or CLEARS.

**Controls.**
- (c1) The extended coefficient function reproduces `pt_engine.ps_gauge_coeffs` on the engine's two contents, and
  gives b = (4/3, 26/3, 26/3) for K2, the S1 report's MENU-LR value.
- (c2) m_R reproduces the recorded 4.518 x 10^13 GeV to within 5 %.
- (c3) A one-loop integration reproduces the one-loop analytic M_U to 1e-6.

**Expectation (one-loop estimates, written before computing).**
- K0-K3: EXCLUDED, with M_U ~ 1.5-2.5 x 10^15.
- K2 + X2 and K2 + X3: MARGINAL, ~ 6 x 10^15.
- K2 + X6: CLEARS, ~ 1.1 x 10^16.
- K1 + anything: at most borderline.
- Prior: SURVIVES-WITH-EXTRAS 70 %, KILLED 25 %, SURVIVES 5 %.

### B1. What a result would mean

- **KILLED.** The healthy cousin fails on proton decay with the bundle's content, and the fourteen-direction line
  closes.
- **SURVIVES-WITH-EXTRAS.** The healthy cousin is viable only if some extra multiplet lives near m_R, far below M_U;
  for example a component of the 54 itself. That split spectrum needs its own reason. The bundle would supply the
  breaking pattern (Pati-Salam from the DeWitt signature) but not the split.
- **SURVIVES.** The bundle's own content is compatible with the SO(10) completion.

### B2. Results (run 1, 9 Oct 2026; `so10_unification_check.py`, log `so10_unification_check_run1_output.txt`)

**Verdict: SURVIVES-WITH-EXTRAS, only marginally.**
- **No bundle-consistent content passes on its own.**
  - K0-K3 give M_U = 0.86-1.35 x 10^15 GeV. That is 0.18-0.30 of the bound M_* = 4.5-4.9 x 10^15 GeV.
  - tau_p ~ 3 x 10^31 to 2 x 10^32 yr, against Super-K's 2.4 x 10^34.
- **No single declared extra is enough.** The best is K2 + X3, with the 54's (20',1,1) light: 3.3 x 10^15 GeV,
  0.66 M_*.
- **One configuration passes: K2 + X6.** That is the full menu plus a real (15,1,1) and the 54's real (20',1,1), all at
  m_R.
  - M_U = 6.2 x 10^15 GeV = 1.22 M_*: MARGINAL.
  - tau_p ~ 5 x 10^34 yr.
  - *30 Oct (proton-decay audit, `../proton_decay_audit_2026-10-29/NOTE.md` Sec. 0 items 2-3, refereed): the rate
    formula used here lacked a Fierz factor 2. Corrected, the bound rises to 5.1-6.0 x 10^15 GeV (2022 lattice W0;
    5.5-6.5 x 10^15 with the 2017 value). K2 + X6 then sits at 1.03 +- 0.11 of it, tau_p ~ 2.7 x 10^34 yr. By this
    section's rule that is MARGINAL with the 2022 W0 and EXCLUDED (0.95) with the 2017 one, so the verdict
    SURVIVES-WITH-EXTRAS now rests on the lattice input. K0-K3 sit at 0.15-0.26 of the bound.*
- **Expectation against result.**
  - The one-loop estimates in B0 used rough couplings at m_R, with Delta(1/alpha) = 4.67. The engine's two-loop SM
    values give 4.04, which lowers every M_U by a factor of about 1.7.
  - So the single extras, expected MARGINAL, are EXCLUDED, and X6, expected to CLEAR, is only MARGINAL.
  - The verdict is the one rated most likely beforehand (70 %), but weaker than expected.

**Controls.**
- (c1) Copy and engine agree exactly, and K2 has b = (4/3, 26/3, 26/3).
- (c2) m_R = 4.517990 x 10^13 GeV, ratio 1.0000 to the record.
- (c3) Analytic and integrated one-loop M_U agree to 1e-11.
- K2's two-loop M_U = 1.353 x 10^15 GeV reproduces the S1 report's Lambda_MENU = 1.35 x 10^15.

**Couplings at m_R (two-loop SM):** 1/alpha_1 = 41.36, 1/alpha_2 = 42.97, 1/alpha_3 = 38.94, y_t = 0.459.

| content | bL - b4 | M_U (1 loop) | M_U (2 loops) | 1/alpha_U | M_U / M_* | tau_p [yr] | label |
|---|---|---|---|---|---|---|---|
| K0 | 7.33 | 1.44e15 | 1.32e15 | 44.7 | 0.30 | 1.8e32 | EXCLUDED |
| K1 | 8.33 | 9.48e14 | 8.63e14 | 40.7 | 0.18 | 2.8e31 | EXCLUDED |
| K2 | 7.33 | 1.44e15 | 1.35e15 | 37.3 | 0.28 | 1.4e32 | EXCLUDED |
| K3 | 8.00 | 1.08e15 | 1.00e15 | 37.8 | 0.21 | 4.3e31 | EXCLUDED |
| K1 + X1 | 7.67 | 1.24e15 | 1.14e15 | 40.5 | 0.24 | 8.3e31 | EXCLUDED |
| K1 + X2 | 7.00 | 1.69e15 | 1.60e15 | 40.2 | 0.34 | 3.2e32 | EXCLUDED |
| K1 + X3 | 7.00 | 1.69e15 | 1.65e15 | 40.2 | 0.35 | 3.6e32 | EXCLUDED |
| K1 + X4 | 9.33 | 6.84e14 | 6.18e14 | 40.5 | 0.13 | 7.2e30 | EXCLUDED |
| K1 + X5 | 8.00 | 1.08e15 | 1.02e15 | 40.0 | 0.22 | 5.1e31 | EXCLUDED |
| K1 + X6 | 6.33 | 2.48e15 | 2.52e15 | 39.9 | 0.53 | 1.9e33 | EXCLUDED |
| K2 + X1 | 6.67 | 2.03e15 | 1.97e15 | 36.6 | 0.40 | 6.1e32 | EXCLUDED |
| K2 + X2 | 6.00 | 3.10e15 | 3.16e15 | 35.8 | 0.63 | 3.8e33 | EXCLUDED |
| K2 + X3 | 6.00 | 3.10e15 | 3.32e15 | 35.7 | 0.66 | 4.6e33 | EXCLUDED |
| K2 + X4 | 8.33 | 9.48e14 | 8.73e14 | 37.5 | 0.18 | 2.4e31 | EXCLUDED |
| K2 + X5 | 7.00 | 1.69e15 | 1.69e15 | 36.2 | 0.34 | 3.2e32 | EXCLUDED |
| K2 + X6 | 5.33 | 5.25e15 | 6.20e15 | 34.6 | 1.22 | 5.3e34 | MARGINAL |

### B3. What it means

**The healthy cousin is not killed, but it needs a split spectrum.**
- Two extra multiplets (an SU(4) adjoint and the 54's (20',1,1)) must sit about two orders of magnitude below M_U.
- Nothing in the bundle, or in the soldering picture, supplies that split.
- Without the extras, the cousin is excluded by a factor of 3-5 in M_U, i.e. 100-1000 in tau_p.

**Where it survives, it predicts proton decay near the current bound.**
- In the one passing configuration, tau(p -> e+ pi0) ~ 5 x 10^34 yr. That is within Hyper-Kamiokande's reach.
- The separated reading predicts no gauge-mediated nucleon decay at all (Test DIP, reading N: exact baryon number,
  with no X/Y vectors).
- So Hyper-K would discriminate between the two.
- That rests on the rough rate formula. Matrix elements and SO(10)'s extra X' vectors move tau_p by factors of a few;
  thresholds at m_R and M_U move M_U by factors of about 2.

**Caveats.**
- The proton-decay formula is a one-operator-pair estimate.
- No threshold corrections are included.
- All extras sit at m_R.
- Two-loop gauge running, one-loop y_t.
- The soldering mechanism itself, a 54 locked to the DeWitt form through a Lorentz-scalar composite, has not been
  written as a field theory. That remains the open theoretical step.
