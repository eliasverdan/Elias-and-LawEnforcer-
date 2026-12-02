"""Paper 3, version 2: every number that changes with the conformal Higgs benchmark (xi_H = -1/6, reheating phi -> N1 N1).

A. Self-consistent N*, U0, beta, H_inf, m_phi at the conformal reheating temperatures (as reheating_selfconsistent.py,
   with T_rh taken from conformal_higgs_N1_test.log: 7.7e7 to 3.1e8 GeV), and at the paper-3 point for reference.
B. T_max of the reheating plasma, which scales as Gamma^(1/4) at fixed H_end (paper 3: 2e12 GeV at Gamma = 37 GeV).
C. The Weyl-vector dark-matter mass for the window alternative (T_rh = 4.1e9 to 1.03e10 GeV), from paper 3's relic
   scan (Omega proportional to T_rh), as conformal_dm_mass.py does for the benchmark.
D. Gravitational growth of the inflaton during the matter-like phase (inflaton clumps; resonance_structure_test.py C)
   at the conformal widths.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

MP, As, gstar, eta = 2.435e18, 2.1e-9, 106.75, 1e-4
s6 = np.sqrt(6)

def run(Tfix=None, xiH=0.0):
    U0 = 1.3e-10
    for _ in range(40):
        U = lambda p: U0 * (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2
        dU = lambda p: U0 * 2 * (1 - 6 * eta * np.sinh(p / s6) ** 2) * (-12 * eta * np.sinh(p / s6) * np.cosh(p / s6) / s6)
        eps = lambda p: 0.5 * (dU(p) / U(p)) ** 2
        pv = s6 * np.arcsinh(1 / np.sqrt(6 * eta))
        pe = brentq(lambda p: eps(p) - 1, 0.5, pv - 1e-6); rho_end = 1.5 * U(pe)
        Nf = lambda p0: quad(lambda p: -U(p) / dU(p), p0, pe, limit=1000)[0]
        m = np.sqrt(U0 * 16 * (1 + 6 * eta) / 12) * MP
        G = 4 * (1 + 6 * xiH) ** 2 * m ** 3 / (192 * np.pi * MP ** 2 * (1 + 6 * eta))
        T = Tfix if Tfix else (90 / (np.pi ** 2 * gstar)) ** 0.25 * np.sqrt(G * MP)
        N = 52.0
        for _ in range(20):
            ps = brentq(lambda p: Nf(p) - N, 1e-6, pe - 1e-6); Vs = U(ps)
            lnr = np.log(np.pi ** 2 / 30 * gstar * (T / MP) ** 4 / rho_end)
            N = 66.89 - np.log(0.05 / (67.3 / 2.998e5)) + 0.25 * np.log(Vs ** 2 / rho_end) + lnr / 12 - np.log(gstar) / 12
        ps = brentq(lambda p: Nf(p) - N, 1e-6, pe - 1e-6)
        U0 *= As / (U(ps) / (24 * np.pi ** 2 * eps(ps)))
    return dict(N=N, U0=U0, beta=1 / (16 * U0), m=m, H=np.sqrt(U(ps) / 3) * MP, Hend=np.sqrt(rho_end / 3) * MP, T=T)

print("A. Normalisation (slow-roll A_s, as reheating_selfconsistent.py; paper 3 quotes the exact MS values)")
ref = run(xiH=0.0)
for lab, kw in [('paper 3, xi_H = 0 (Gamma = 37 GeV)', dict(xiH=0.0)), ('conformal, T_rh = 7.7e7', dict(Tfix=7.74e7)),
                ('conformal, T_rh = 1.9e8', dict(Tfix=1.89e8)), ('conformal, T_rh = 3.1e8', dict(Tfix=3.07e8))]:
    d = run(**kw)
    print(f"  {lab:<36} N* = {d['N']:.2f}  U0 = {d['U0']:.3e}  beta = {d['beta']:.2e}  H* = {d['H']:.2e}  m_phi = {d['m']:.2e}"
          f"   (ratios to paper 3: U0 x{d['U0'] / ref['U0']:.3f}, m x{d['m'] / ref['m']:.3f})")
Hend = ref['Hend']
print(f"  H_end = {Hend:.2e} GeV")

print("\nB. T_max ~ Gamma^(1/4) (paper 3: 2e12 GeV at 37 GeV)")
for lab, G in [('conformal, kappa = 1', 8.42e-3), ('conformal, with anomaly, kappa = 0.1', 0.133)]:
    print(f"  {lab:<38} Gamma = {G:.2e} GeV: T_max ~ {2e12 * (G / 37) ** 0.25:.1e} GeV")

print("\nC. Dark-matter mass in the window (paper 3's scan; Omega proportional to T_rh)")
rows = [(6.09e13, 22.06), (7.31e13, 2.916), (8.53e13, 0.4084), (9.30e13, 0.1193), (9.74e13, 0.0602), (1.22e14, 0.00149)]
lm, lO = np.log([r[0] for r in rows]), np.log([r[1] for r in rows])
for T in (4.1e9, 5.13e9, 1.03e10):
    mm = np.exp(np.interp(-np.log(0.12 * 5.06e9 / T), -lO, lm))
    print(f"  T_rh = {T:.2e} GeV: m_omega = {mm:.2e} GeV")

print("\nD. Matter-like phase and inflaton clumps (resonance_structure_test.py C)")
MPg = MP
ns = 0.9615
for lab, G in [('paper 3 (37 GeV)', 37.0), ('conformal, kappa = 1', 8.42e-3), ('conformal, anomaly, kappa = 0.1', 0.133)]:
    growth = (Hend / G) ** (2 / 3)
    zeta = np.sqrt(As * np.exp(-50 * (1 - ns)))
    need = 5 / (2 * zeta)
    ak_max = growth / need
    k_ratio = ak_max ** -0.5
    H_k = Hend * ak_max ** -1.5
    M_lo = 4 * np.pi * MPg ** 2 / Hend * 1.783e-24
    M_hi = 4 * np.pi * MPg ** 2 / H_k * 1.783e-24
    print(f"  {lab:<32} a_rh/a_end = {growth:.1e}; scales from the last {np.log(1 / k_ratio):.1f} e-folds collapse;"
          f" clump masses ~{M_lo:.0f} g to ~{M_hi:.1e} g")
