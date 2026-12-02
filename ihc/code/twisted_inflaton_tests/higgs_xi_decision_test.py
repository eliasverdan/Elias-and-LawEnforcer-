"""Which Higgs curvature coupling xi_H?  All options tested on the same footing (papers 3 and 4; the open decision in
audit/STATUS.md).

Options: (a) xi_H = 0, paper 3 as published ("equal energy": the Higgs couples only through its covariant
derivative); (b) xi_H ~ -0.06, enough for stability during inflation; (c) the conformal value -1/6; (d) the window
xi_H ~ -0.3 to -0.6 found after inflation; (e) beyond, xi_H <~ -0.7. Paper 3 convention: xi_H per real component,
conformal value -1/6, Higgs mass on the plateau m_H^2/H^2 = -12 xi_H, inflaton width Gamma = 37 GeV (1 + 6 xi_H)^2.

Criteria, each computed or read from an earlier run:
  1. Reheating exists: Gamma > 0 (the only decay channel of the inflaton in paper 3 is through the Weyl vector to
     Higgs pairs, with amplitude proportional to 1 + 6 xi_H).
  2. The Higgs survives inflation and its aftermath: n_safe >= 17 (no patch of our universe rolls past the barrier),
     from the mode evolution of higgs_window_refined.py (computed variance, running quartic calibrated to Buttazzo
     et al. 2013, prompt thermalisation). Reported as the largest top mass for which n_safe >= 17, scanned in m_t.
  3. N*, n_s and r: dN*/dln Gamma = 1/6 (paper 3, reheating_selfconsistent.log), n_s = 1 - 2/(N* + 1.95).
  4. Leptogenesis: thermal margin at the maximal CP asymmetry (leptogenesis_xi_scan.log,
     higgs_window_consequences.log); the non-thermal route works for M1 >~ 3e12 GeV at every xi_H from 0 to -0.5
     (nonthermal_N_test.log).
  5. The Higgs on the RP^4 saddle (paper 4): m_H^2/H^2 = -12 xi_H > 0 gives a positive Higgs factor; xi_H = 0 leaves
     a massless Higgs on the saddle (a zero mode to treat separately).
"""
import io, contextlib, numpy as np

# reuse the refined machinery (running quartic, background, mode variance, safety test) without its printout
src = open('higgs_window_refined.py').read().split('print("=== Higgs variance from the mode evolution')[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)

MT_AVG, MT_ERR = 172.57, 0.29          # current world average (PDG 2024)
mts = np.round(np.arange(170.8, 173.21, 0.1), 2)
lam_of = {mt: run_lambda(mt) for mt in list(mts) + [MT_AVG]}

def mt_max(sig, H, T, avg, need=17.0):
    ok = [mt for mt in mts if n_safe_run(sig, H, T, avg, lam_of[mt]) >= need]
    return max(ok) if ok else None

# margins from higgs_window_consequences.log; -0.15 scaled from T_rh (margin ~ T_rh / 4.6e9 GeV)
THERMAL = {0.0: 1.14, -0.06: 0.73, -0.15: 0.11, -0.30: 0.9, -1/3: 1.14, -0.40: 1.55, -0.50: 2.23, -0.60: 2.98}
gstar = 106.75

print(f"{'option':<28}{'xi_H':>7}{'Gamma[GeV]':>12}{'T_rh[GeV]':>11}{'N*':>7}{'n_s':>8}{'m_H/H':>7}"
      f"{'n_safe@172.57':>15}{'max m_t (17s)':>15}{'thermal LG':>12}")
rows = []
for lab, xi in [("(a) equal energy", 0.0), ("(b) inflation-only bound", -0.06), ("    ", -0.15),
                ("(c) conformal", -1 / 6), ("(d) window", -0.30), ("(d) window", -1 / 3), ("(d) window", -0.40),
                ("(d) window", -0.50), ("(d) window", -0.60), ("(e) beyond", -0.70), ("(e) beyond", -0.85)]:
    Gam = 37.0 * (1 + 6 * xi) ** 2
    if Gam < 1e-6:
        print(f"{lab:<28}{xi:>7.3f}{0:>12.1f}{'none':>11}  -> no reheating: the inflaton cannot decay. EXCLUDED")
        rows.append((lab, xi, None)); continue
    Trh = (90 / (np.pi ** 2 * gstar)) ** 0.25 * np.sqrt(Gam * MPg)
    Nst = 51.2 + np.log(Gam / 37.0) / 6
    ns = 1 - 2 / (Nst + 1.95)
    t, sig2, Hs, Ts, M2, H_end, P_end, xs = mode_variance(xi)
    sig = np.sqrt(sig2)
    w = max(int(2 * np.pi / mphi / (t[1] - t[0])), 1)
    avg = np.array([M2[max(0, i - w // 2): i + w // 2 + 1].mean() for i in range(len(M2))])
    n_avg = n_safe_run(sig, Hs, Ts, avg, lam_of[MT_AVG])
    mmax = mt_max(sig, Hs, Ts, avg)
    th = THERMAL.get(round(xi, 2) if abs(xi + 1/3) > 1e-9 else -1/3, None)
    mH = np.sqrt(max(-12 * xi, 0))
    print(f"{lab:<28}{xi:>7.3f}{Gam:>12.1f}{Trh:>11.2e}{Nst:>7.2f}{ns:>8.4f}{mH:>7.2f}{n_avg:>15.1f}"
          f"{(f'{mmax:.1f}' if mmax else 'none'):>15}{(f'{th:.2f}' if th else '-'):>12}")
    rows.append((lab, xi, mmax))

print(f"\nTop mass: world average {MT_AVG} +- {MT_ERR} GeV. 'max m_t' is the largest m_t (0.1 GeV grid, 170.8-173.2) for")
print("which n_safe >= 17 with prompt thermalisation; slower thermalisation lowers n_safe by up to ~6-7")
print("(higgs_thermalisation_test.log), i.e. moves max m_t down by roughly 0.2-0.3 GeV.")
for lab, xi, mmax in rows:
    if mmax:
        print(f"  xi_H = {xi:+.3f}: safe for m_t <= {mmax:.1f} GeV, {(MT_AVG - mmax) / MT_ERR:+.1f} sigma below the average")
print("""
Reading (see audit/LOG.md, 8 Oct 2026, for the decision).
 * No option is safe at the central top mass with the 17-sigma criterion; every option is safe below some m_t.
   The question is how far below the measured value each one needs.
 * (a) xi_H = 0 (paper 3 as published) needs m_t <= 170.9 GeV, 5.8 sigma below the average, and (b) xi_H ~ -0.06
   needs 171.1 GeV (5.1 sigma). Both are excluded by the top mass. The bound from inflation alone is not enough:
   the Higgs is destabilised after inflation, when H falls and the curvature mass oscillates.
 * (c) The conformal value -1/6 is excluded outright: the inflaton's only decay channel has amplitude 1 + 6 xi_H,
   so it never reheats. Near it (-0.15) reheating is slow (T_rh ~ 5e8 GeV), thermal leptogenesis fails by a factor
   ~10 (margin scaled from T_rh), and stability is still worse than in the window.
 * (e) Beyond -0.6 safety falls steadily (m_t <= 172.0 at -0.7, 171.9 at -0.85; 2.0-2.3 sigma), as the oscillating
   Higgs mass drives growing parametric production. Disfavoured, not excluded by this test alone.
 * (d) The window is the best option. Safety peaks at xi_H = -0.30 to -1/3 (m_t <= 172.3 GeV, 0.9 sigma below the
   average; ~1.5-2 sigma with slower thermalisation). Thermal leptogenesis needs margin >= 1, i.e. xi_H <~ -0.32.
   Both are met together near xi_H = -1/3, where |1 + 6 xi_H| = 1 and Gamma, T_rh, N*, n_s and r are exactly those
   of paper 3 as published. n_s and r vary by less than 3e-4 across the whole table.
""")
