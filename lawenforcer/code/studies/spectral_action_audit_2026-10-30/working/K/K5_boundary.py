"""K5_boundary.py (run 2: run 1 inverted the field rescaling in the three Yukawa extractions -- a script bug, log kept as K5_boundary_run1_output.txt)
 -- auditor K, 30 Oct 2026. The pairing of fermion masses (eig D_E, K2/K5) with the bosonic a4
normalisation, end to end, in the RS basis (RS l.1140-1165), independent of the Clifford construction of K_ops.py.

D_E = [[A, M], [M^dag, conj A]] on C^16 + C^16 (particles, antiparticles), C^16 = C^4 (colour) x C^4 (L1, L2, R1, R2),
A = sum_I |I><I| x [[0, Y_I], [Y_I^dag, 0]], Y_I = k_I diag(h_u, 0) (up-type slot), M = T H T^T, H = sigma e_nu e_nu^T.
a4 (flat, constant fields): kinetic c4 Tr_32 (dD)^2 and potential c4 Tr_32 D^4, c4 = f0/(8 pi^2) (spinor trace 4 and
(1/2)E^2 included), f0 = pi^2/(2 g^2) (C = 12). Fermion masses: eigenvalues of D_E (K2: the repaired shells).
Engine conventions (pt_engine.py l.11-13): V4 = (lam_h h^4 + 2 lam_hs h^2 s^2 + lam_s s^4)/4, h, s canonical real,
|h_u|^2 = h^2/2, m_t = y_t <h_u>, M_N = f <s>.  Compare with pt_engine.boundary_at_Lambda(g, n) (formulas copied).
"""
import numpy as np, math

PASS = [0, 0]
def rep(ok, msg):
    PASS[0 if ok else 1] += 1
    print(('[PASS] ' if ok else '[FAIL] ') + msg)
def ctrl(rej, msg):
    PASS[0 if rej else 1] += 1
    print(('[CONTROL OK: rejects] ' if rej else '[CONTROL BROKEN] ') + msg)

def DE(hu, sigma, kt, kn):
    A = np.zeros((16, 16), complex)
    for I in range(4):
        k = kt if I < 3 else kn
        Y = np.array([[k * hu, 0], [0, 0]], complex)            # L1 <- R1 (up-type)
        blk = np.block([[np.zeros((2, 2)), Y], [Y.conj().T, np.zeros((2, 2))]])
        A[4 * I:4 * I + 4, 4 * I:4 * I + 4] = blk
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1
    H = np.zeros((8, 8), complex); H[6, 6] = sigma               # e_nu = lepton colour (I=3), R1 slot
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])

def boundary_at_Lambda(g, n):                                    # copied from pt_engine.py l.419-423
    yt = 2.0 * g / math.sqrt(3.0 + n)
    return [g, g, g, yt, math.sqrt(n) * yt, 2.0 * g,
            4.0 * g * g * (3.0 + n * n) / (3.0 + n) ** 2, 8.0 * g * g * n / (3.0 + n), 8.0 * g * g]

for (g, kt, kn) in ((0.528, 1.0, 1.3), (0.61, 0.7, 0.35), (0.45, 1.0, 1.0)):
    n = (kn / kt) ** 2
    f0 = math.pi ** 2 / (2 * g * g); c4 = f0 / (8 * math.pi ** 2)
    D0 = DE(0, 0, kt, kn)
    rep(np.max(np.abs(DE(0.3 + 0.2j, 0.7, kt, kn) - DE(0.3 + 0.2j, 0.7, kt, kn).conj().T)) < 1e-15, 'D_E Hermitian (g=%.3f, n=%.3f)' % (g, n))
    # real directions: h (h_u = h/sqrt2) and s (sigma = s)
    Eh = DE(1 / math.sqrt(2), 0, kt, kn); Es = DE(0, 1.0, kt, kn)
    Th = np.trace(Eh @ Eh).real; Ts = np.trace(Es @ Es).real
    rep(abs(np.trace(Eh @ Es)) < 1e-15, 'kinetic metric diagonal in (h, s)')
    # canonical: c4 T (d phi)^2 = (1/2)(d phi_c)^2  ->  phi = phi_c / sqrt(2 c4 T)
    nh, ns = 1 / math.sqrt(2 * c4 * Th), 1 / math.sqrt(2 * c4 * Ts)
    # quartic coefficients from Tr D^4 on a grid: c4 Tr D^4 = c4 (al h^4 + 2 be h^2 s^2 + ga s^4)
    def tr4(h, s):
        D = DE(h / math.sqrt(2), s, kt, kn); return np.trace(np.linalg.matrix_power(D, 4)).real
    al = tr4(1, 0); ga = tr4(0, 1); be = (tr4(1, 1) - al - ga) / 2
    chk = abs(tr4(0.7, 1.9) - (al * 0.7 ** 4 + 2 * be * 0.7 ** 2 * 1.9 ** 2 + ga * 1.9 ** 4)) < 1e-10 * tr4(0.7, 1.9)
    rep(chk, 'Tr D^4 is exactly al h^4 + 2 be h^2 s^2 + ga s^4 (quartic, no odd terms)')
    # canonical quartics in the engine convention V = (lh h_c^4 + 2 lhs h_c^2 s_c^2 + ls s_c^4)/4
    lh = 4 * c4 * al * nh ** 4; lhs = 4 * c4 * be * nh ** 2 * ns ** 2; ls = 4 * c4 * ga * ns ** 4
    # fermion masses from the spectrum of D_E: top = k_t |h_u|, nu_R Majorana = sigma (at kn h -> 0)
    D_t = DE(1 / math.sqrt(2), 0, kt, kn); ev = np.sort(np.abs(np.linalg.eigvalsh(D_t)))
    mt_per_h = kt / math.sqrt(2)
    rep(np.min(np.abs(ev - mt_per_h)) < 1e-12, 'top mass per unit h is an eigenvalue of D_E: k_t/sqrt2')
    yt = mt_per_h * nh * math.sqrt(2)          # h = nh h_c; m_t = (k_t/sqrt2) h = y_t h_c/sqrt2 -> y_t = sqrt2 nh m_t/h
    ynu = (kn / math.sqrt(2)) * nh * math.sqrt(2)
    MN_per_s = np.max(np.abs(np.linalg.eigvalsh(DE(0, 1.0, kt, kn))))
    f = MN_per_s * ns                          # s = ns s_c; M_N = s = f s_c
    mine = [yt, ynu, f, lh, lhs, ls]
    eng = boundary_at_Lambda(g, n)[3:]
    names = ['y_t', 'y_nu', 'f', 'lam_h', 'lam_hs', 'lam_s']
    print('   g=%.3f n=%.4f: derived %s' % (g, n, np.round(mine, 6)))
    print('                   engine  %s' % np.round(eng, 6))
    rep(max(abs(a - b) / abs(b) for a, b in zip(mine, eng)) < 1e-12, 'all six boundary values equal pt_engine.boundary_at_Lambda')
    # CC2012 singlet-mixing check: lam_eff = lam_h - lam_hs^2/lam_s = 4 g^2 (3 - n^2)/(3+n)^2
    rep(abs((lh - lhs ** 2 / ls) - 4 * g * g * (3 - n * n) / (3 + n) ** 2) < 1e-12, 'Schur complement lam_h - lam_hs^2/lam_s = 4g^2(b - 2e^2/d)/a^2 (CC2012)')
    # controls: a Weyl-counted Higgs kinetic trace (particles only) and a doubled lam_hs must be rejected
    yt_wrong = mt_per_h * (1 / math.sqrt(2 * c4 * Th / 2)) * math.sqrt(2)
    ctrl(abs(yt_wrong - eng[0]) > 1e-3, 'trace over particles only (no J-doubling in the Higgs kinetic term) gives y_t = %.4f != %.4f' % (yt_wrong, eng[0]))
    ctrl(abs(2 * lhs - eng[4]) > 1e-3, 'lam_hs in the complex-field convention (2x engine) differs from the engine value')
print('\nPASS %d, FAIL/BROKEN %d' % tuple(PASS))
