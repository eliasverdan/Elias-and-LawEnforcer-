"""One-loop gauge unification with the derived Pati-Salam Higgs content, plus the
spectral-action Yukawa/quartic boundary conditions and their low-energy consequences.

Conventions: alpha_1 = (5/3) alpha_Y (GUT normalisation); d(alpha_i^-1)/dt = -b_i/(2 pi), t = ln mu.
PS matching at m_R (tree): alpha_3^-1 = alpha_4^-1, alpha_2^-1 = alpha_L^-1,
alpha_1^-1 = (3/5) alpha_R^-1 + (2/5) alpha_4^-1.  Spectral boundary at Lambda: alpha_4 = alpha_L = alpha_R.
"""
import numpy as np
from math import pi, log, exp, sqrt

# ---------------- one-loop coefficients ----------------
def ps_coeffs(content):
    """content: dict of complex-scalar multiplets -> count.  Returns (b4, bL, bR)."""
    T = {  # (T_SU4, T_L, T_R) Dynkin index sums per complex multiplet
        'Phi(1,2,2)': (0, 1, 1),           # T(2)=1/2 x 2 copies
        'Sigma(4b,1,2)': (1, 0, 2),        # T(4)=1/2 x 2 ; T(2)=1/2 x 4
        'H10(10,1,3)': (9, 0, 20),         # T(10)=3 x 3 ; T(3)=2 x 10
        'H6(6,1,1)': (1, 0, 0),            # T(6)=1
    }
    b4 = -44/3 + 4.0   # gauge + 3 families of 16 (each 16 contributes index 2 to every factor)
    bL = -22/3 + 4.0
    bR = -22/3 + 4.0
    for k, n in content.items():
        t4, tl, tr = T[k]
        b4 += n * t4 / 3; bL += n * tl / 3; bR += n * tr / 3
    return b4, bL, bR

SCEN = {
    'composite (Phi+Sigma)': {'Phi(1,2,2)': 1, 'Sigma(4b,1,2)': 1},
    'general (Phi+Sigma+H)': {'Phi(1,2,2)': 1, 'Sigma(4b,1,2)': 1, 'H10(10,1,3)': 1, 'H6(6,1,1)': 1},
    'bidoublet only (Phi)': {'Phi(1,2,2)': 1},
}
B_SM = (41/10, -19/6, -7.0)      # SM, one Higgs doublet, GUT-normalised U(1)
B_2HDM = (21/5, -3.0, -7.0)

def two_scale_fit(ainv0, bsm, bps):
    """Solve for t_R = ln(m_R/mu0), u = ln(Lambda/m_R), alpha_U^-1 given alpha_i^-1(mu0)."""
    a1, a2, a3 = ainv0
    b1, b2, b3 = bsm
    b4, bL, bR = bps
    # at m_R: a_i(m_R) = a_i - b_i t/(2pi).  PS: a_4(mR)=a3(mR), a_L=a2(mR), a_R from a1 = 3/5 a_R + 2/5 a_4
    # at Lambda: a_j(mR) - b_j u/(2pi) = aU for j=4,L,R.  Unknowns x=(t,u,aU).
    # a_R(mR) = (5/3)(a1(mR) - (2/5) a3(mR)) = (5/3) a1(mR) - (2/3) a3(mR)
    # eqs: a3 - b3 t/2pi - b4 u/2pi - aU = 0
    #      a2 - b2 t/2pi - bL u/2pi - aU = 0
    #      (5/3)(a1 - b1 t/2pi) - (2/3)(a3 - b3 t/2pi) - bR u/2pi - aU = 0
    M = np.array([[-b3/(2*pi), -b4/(2*pi), -1],
                  [-b2/(2*pi), -bL/(2*pi), -1],
                  [-(5/3)*b1/(2*pi) + (2/3)*b3/(2*pi), -bR/(2*pi), -1]])
    rhs = -np.array([a3, a2, (5/3)*a1 - (2/3)*a3])
    t, u, aU = np.linalg.solve(M, rhs)
    return t, u, aU

print("=== 1. Reproduce the 2026-09-10 reassessment two-scale fit (Gate-426 anchors at mu0 = m_t) ===")
G_LOW = np.array([0.4632, 0.6478, 1.1666]); MU0 = 172.69
ainv_low = 4*pi/G_LOW**2
for name, (bps) in [('minimal = composite', ps_coeffs(SCEN['composite (Phi+Sigma)']))]:
    t, u, aU = two_scale_fit(ainv_low, B_SM, bps)
    print(f"{name}: b_PS = ({bps[0]:.4f}, {bps[1]:.4f}, {bps[2]:.4f})  m_R = {MU0*exp(t):.4e} GeV, Lambda = {MU0*exp(t+u):.4e} GeV, g_U = {sqrt(4*pi/aU):.5f}")
print("   reassessment quoted: m_R = 3.99914e13, Lambda = 2.33469e15, g_U = 0.52800")

print("\n=== 2. PDG inputs at M_Z ===")
MZ = 91.1876; ainv_em = 127.951; s2 = 0.23121; alphas = 0.1180
a1 = (3/5)*(1 - s2)*ainv_em; a2 = s2*ainv_em; a3 = 1/alphas
print(f"alpha_1^-1 = {a1:.3f}, alpha_2^-1 = {a2:.3f}, alpha_3^-1 = {a3:.3f} at M_Z")
results = {}
for scen, content in SCEN.items():
    bps = ps_coeffs(content)
    for lowname, bsm in [('SM below m_R', B_SM), ('2HDM below m_R', B_2HDM)]:
        t, u, aU = two_scale_fit((a1, a2, a3), bsm, bps)
        mR, Lam, gU = MZ*exp(t), MZ*exp(t+u), sqrt(4*pi/aU)
        ok = (u > 0) and (t > 0)
        results[(scen, lowname)] = (mR, Lam, gU, bps, bsm)
        print(f"{scen:24s} | {lowname:14s} | b_PS=({bps[0]:+.3f},{bps[1]:+.3f},{bps[2]:+.3f}) | m_R = {mR:.3e}  Lambda = {Lam:.3e}  g_U = {gU:.4f}  alpha_U^-1 = {aU:.2f}  {'ok' if ok else 'INCONSISTENT (ordering)'}")

print("\n=== 3. Spectral-action boundary conditions at Lambda and their low-energy consequences ===")
print("Relations (derived in fst_result / CCM structure, PS-unified Yukawas y_nu=y_t, y_e=y_b, top-dominated):")
print("   Y2 := sum over the 16 of |y|^2 = 4 g_U^2  ->  4 y_t^2 = 4 g_U^2  ->  y_t(Lambda) = g_U")
print("   lambda(Lambda) = 4 g_U^2 b/a^2 with a = 4 y_t^2, b = 4 y_t^4  ->  lambda(Lambda) = g_U^2   (V = lambda (H^dag H)^2, m_H^2 = 2 lambda v^2)")
v = 246.22; mt_pole = 172.6; yt_mt_obs = 0.935; mH_obs = 125.2

def run_down(mR, Lam, gU, bps, bsm, c_ps=5.5, lam_ps_mode='hold'):
    """Integrate y_t and lambda from Lambda down to m_t with RK4 in t=ln mu."""
    def rk4(f, y, t0, t1, n):
        h = (t1 - t0)/n; t = t0
        for _ in range(n):
            k1 = f(t, y); k2 = f(t + h/2, y + h*k1/2); k3 = f(t + h/2, y + h*k2/2); k4 = f(t + h, y + h*k3)
            y = y + h*(k1 + 2*k2 + 2*k3 + k4)/6; t += h
        return y
    b4, bL, bR = bps; b1, b2, b3 = bsm
    # PS regime: state = (g4, gL, gR, yt, lam)
    def f_ps(t, s):
        g4, gL, gR, yt, lam = s
        dg4 = b4*g4**3/(16*pi**2); dgL = bL*gL**3/(16*pi**2); dgR = bR*gR**3/(16*pi**2)
        dyt = yt*(c_ps*yt**2 - (45/4)*g4**2 - (9/4)*gL**2 - (9/4)*gR**2)/(16*pi**2)
        if lam_ps_mode == 'hold':
            dlam = 0.0
        else:  # SM-like proxy with g2->gL, g'^2 -> (3/5)g1^2 ~ use gR as proxy for hypercharge strength
            g2, gp2 = gL, (3/5)*gR**2
            dlam = (24*lam**2 + 12*lam*yt**2 - 6*yt**4 - 3*lam*(3*g2**2 + gp2) + (3/8)*(2*g2**4 + (g2**2 + gp2)**2))/(16*pi**2)
        return np.array([dg4, dgL, dgR, dyt, dlam])
    def f_sm(t, s):
        g1, g2, g3, yt, lam = s
        dg1 = b1*g1**3/(16*pi**2); dg2 = b2*g2**3/(16*pi**2); dg3 = b3*g3**3/(16*pi**2)
        dyt = yt*((9/2)*yt**2 - 8*g3**2 - (9/4)*g2**2 - (17/20)*g1**2)/(16*pi**2)
        gp2 = (3/5)*g1**2
        dlam = (24*lam**2 + 12*lam*yt**2 - 6*yt**4 - 3*lam*(3*g2**2 + gp2) + (3/8)*(2*g2**4 + (g2**2 + gp2)**2))/(16*pi**2)
        return np.array([dg1, dg2, dg3, dyt, dlam])
    s = np.array([gU, gU, gU, gU, gU**2])
    s = rk4(f_ps, s, log(Lam), log(mR), 4000)
    g4, gL, gR, yt, lam = s
    # matching to SM at m_R
    a4, aL, aR = 4*pi/g4**2, 4*pi/gL**2, 4*pi/gR**2
    a1m = (3/5)*aR + (2/5)*a4
    s = np.array([sqrt(4*pi/a1m), gL, g4, yt, lam])
    s = rk4(f_sm, s, log(mR), log(mt_pole), 6000)
    return s

for (scen, lowname), (mR, Lam, gU, bps, bsm) in results.items():
    if lowname != 'SM below m_R':
        continue
    for mode in ('hold', 'proxy'):
        g1, g2, g3, yt, lam = run_down(mR, Lam, gU, bps, bsm, lam_ps_mode=mode)
        mt_ms = yt*v/sqrt(2); mt_p = mt_ms*(1 + 4*alphas/(3*pi))
        mH = sqrt(2*max(lam, 0))*v if lam > 0 else float('nan')
        print(f"{scen:24s} [lambda above m_R: {mode:5s}] y_t(m_t) = {yt:.3f} (obs {yt_mt_obs})  m_t(MSbar) = {mt_ms:.1f}  m_t(pole,1-loop) = {mt_p:.1f} (obs {mt_pole})  "
              f"lambda(m_t) = {lam:+.4f} -> m_H = {mH:.1f} GeV (obs {mH_obs})")
    # gauge closure check: run-down gauge couplings vs PDG-at-M_Z (consistency of the fit)
    a1r, a2r, a3r = 4*pi/g1**2, 4*pi/g2**2, 4*pi/g3**2
    print(f"{'':24s} gauge check at m_t: alpha^-1 = ({a1r:.2f}, {a2r:.2f}, {a3r:.2f}) vs PDG run to m_t ~ ({a1 - (41/10)*log(mt_pole/MZ)/(2*pi):.2f}, {a2 + (19/6)*log(mt_pole/MZ)/(2*pi):.2f}, {a3 + 7*log(mt_pole/MZ)/(2*pi):.2f})")

print("\n=== 4. Sensitivity of the m_t prediction to the PS Yukawa coefficient c_PS and to y_t(Lambda) ===")
scen = 'composite (Phi+Sigma)'; mR, Lam, gU, bps, bsm = results[(scen, 'SM below m_R')]
for c_ps in (4.5, 5.5, 6.5):
    g1, g2, g3, yt, lam = run_down(mR, Lam, gU, bps, bsm, c_ps=c_ps)
    print(f"   c_PS = {c_ps}: y_t(m_t) = {yt:.3f}, m_t(pole) = {yt*v/sqrt(2)*(1+4*alphas/(3*pi)):.1f}")
for scale in (0.9, 1.0, 1.1):
    # vary the boundary y_t(Lambda) = scale * g_U
    def run_scaled():
        s = run_down(mR, Lam, gU, bps, bsm)
        return s
    # quick re-implementation with scaled boundary
    from math import log as _log
    def run_down_scaled(sc):
        # duplicate of run_down with yt(Lambda)=sc*gU
        b4, bL, bR = bps; b1, b2, b3 = bsm
        def rk4(f, y, t0, t1, n):
            h = (t1 - t0)/n; t = t0
            for _ in range(n):
                k1 = f(t, y); k2 = f(t + h/2, y + h*k1/2); k3 = f(t + h/2, y + h*k2/2); k4 = f(t + h, y + h*k3)
                y = y + h*(k1 + 2*k2 + 2*k3 + k4)/6; t += h
            return y
        def f_ps(t, s):
            g4, gL, gR, yt = s
            return np.array([b4*g4**3, bL*gL**3, bR*gR**3, yt*(5.5*yt**2 - (45/4)*g4**2 - (9/4)*gL**2 - (9/4)*gR**2)])/(16*pi**2)
        def f_sm(t, s):
            g1, g2, g3, yt = s
            return np.array([b1*g1**3, b2*g2**3, b3*g3**3, yt*((9/2)*yt**2 - 8*g3**2 - (9/4)*g2**2 - (17/20)*g1**2)])/(16*pi**2)
        s = rk4(f_ps, np.array([gU, gU, gU, sc*gU]), _log(Lam), _log(mR), 4000)
        g4, gL, gR, yt = s
        a1m = (3/5)*(4*pi/gR**2) + (2/5)*(4*pi/g4**2)
        s = rk4(f_sm, np.array([sqrt(4*pi/a1m), gL, g4, yt]), _log(mR), _log(mt_pole), 6000)
        return s[3]
    yt = run_down_scaled(scale)
    print(f"   y_t(Lambda) = {scale:.1f} g_U: y_t(m_t) = {yt:.3f}, m_t(pole) = {yt*v/sqrt(2)*(1+4*alphas/(3*pi)):.1f}")

print("\n=== 5. Seesaw consistency (order of magnitude) ===")
for (scen, lowname), (mR, Lam, gU, bps, bsm) in results.items():
    if lowname != 'SM below m_R': continue
    m_nu3 = (yt_mt_obs*v/sqrt(2))**2/mR * 1e9   # eV, with M_R ~ m_R and y_nu = y_t
    print(f"{scen:24s}: with M_R ~ m_R = {mR:.2e} GeV and y_nu(m_R) ~ y_t: m_nu3 ~ {m_nu3:.2f} eV (observed ~0.05 eV)  -> needs M_R ~ {m_nu3/0.05*mR:.1e} GeV")
