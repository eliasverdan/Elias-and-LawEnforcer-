"""Auditor P: reproduce (1) the left-right parity value m_R = 4.52e13 GeV (RESULTS_2026-09-24_adjoint_parity_tests.md
LR.3) and (2) the finite-Higgs hybrid best point M_t = 186.2 GeV (RESULTS_2026-09-27_finite_higgs_hybrid.md, phi = 1)
with the independent engine."""
import os, sys, math
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import P_sm_rge as SM
import P_ps_engine as E

out = []
def log(s):
    print(s, flush=True); out.append(s)

PI = math.pi
# ------------------------------------------------------------------ (1) m_R from gL = gR with tree matching
def mR_parity(yt_in=None, Mt=E.MT_IN, loops=2):
    y0 = SM.couplings_at_mt(Mt=Mt, Mh=E.MH_IN, a3=E.AS_IN, MW=E.MW_IN)
    if yt_in is not None:
        y0 = y0.copy(); y0[3] = yt_in
    def F(t):
        y = SM.run(y0, Mt, math.exp(t), loops)
        a1, a2, a3 = 4 * PI / y[0] ** 2, 4 * PI / y[1] ** 2, 4 * PI / y[2] ** 2
        return 5.0 / 3.0 * a1 - 2.0 / 3.0 * a3 - a2           # = alpha_R^-1 - alpha_L^-1
    t = brentq(F, math.log(1e12), math.log(1e15), xtol=1e-12)
    return math.exp(t)

m1 = mR_parity()
m2 = mR_parity(yt_in=0.9839)          # SM-phase yt trajectory of a spectral-BC run (Test A's yt(Mt))
m3 = mR_parity(Mt=173.53)             # gauge inputs at a self-consistent M_t = 173.53 (Test M)
m4 = mR_parity(loops=1)
log('m_R(gL=gR, tree matching): physical yt: %.4e ; yt(Mt)=0.9839 trajectory: %.4e ; inputs at Mt=173.53: %.4e ; '
    'one-loop: %.4e' % (m1, m2, m3, m4))
log('RECORD: LR.3 m_R = 4.518e13 (Test A-type trajectory, Mt_in = 172.57); Test M m_R = 4.431e13 (self-consistent Mt)')
# control: wrong matching weight (alpha1^-1 = 1/2 alphaR^-1 + 1/2 alpha4^-1) must move m_R a lot
y0 = SM.couplings_at_mt(Mt=E.MT_IN, Mh=E.MH_IN, a3=E.AS_IN, MW=E.MW_IN)
def Fbad(t):
    y = SM.run(y0, E.MT_IN, math.exp(t), 2)
    a1, a2, a3 = 4 * PI / y[0] ** 2, 4 * PI / y[1] ** 2, 4 * PI / y[2] ** 2
    return 2.0 * a1 - 1.0 * a3 - a2
try:
    mb = math.exp(brentq(Fbad, math.log(1e3), math.log(1e19)))
except ValueError:
    mb = float('nan')
log('CONTROL wrong matching weights: m_R = %.3e (must differ from 4.5e13 by > 10%%: %s)' %
    (mb, not (abs(mb / 4.518e13 - 1) < 0.1)))

# ------------------------------------------------------------------ (2) finite-Higgs hybrid, cutoff 1/a, phi = 1
MPLR = E.MPL_RED

def hyb_residual(x, n, S, tie_KL_zero=False):
    """x = (ln mR, ln(Lam/mR), 4pi/gL(Lam)^2); gR = gL; 1/g4^2 = S + MPLR^2/(6 Lam^2); spectral g -> gS = S^-1/2.
    tie_KL_zero: S is then 1/gL^2 (used to locate S_max)."""
    tR, u, x3 = x
    gL = math.sqrt(4 * PI / x3)
    Lam = math.exp(tR + u)
    SS = 1.0 / gL ** 2 if tie_KL_zero else S
    g4 = 1.0 / math.sqrt(SS + MPLR ** 2 / (6 * Lam ** 2))
    gS = 1.0 / math.sqrt(SS)
    ps, yps, sm = E.down(tR + u, [g4, gL, gL], E.bc_spectral(gS, n), tR, 'composite')
    gs = sm.y[:3, -1]
    return 4 * PI / gs ** 2 - E.targets()

def hyb_eval(n, S, guess, tie=False):
    x = fsolve(hyb_residual, guess, args=(n, S, tie), xtol=1e-13)
    r = hyb_residual(x, n, S, tie)
    if np.max(np.abs(r)) > 1e-7:
        raise RuntimeError('hybrid fit failed n=%g %s' % (n, r))
    tR, u, x3 = x
    gL = math.sqrt(4 * PI / x3)
    SS = 1.0 / gL ** 2 if tie else S
    Lam = math.exp(tR + u)
    g4 = 1.0 / math.sqrt(SS + MPLR ** 2 / (6 * Lam ** 2))
    gS = 1.0 / math.sqrt(SS)
    ps, yps, sm = E.down(tR + u, [g4, gL, gL], E.bc_spectral(gS, n), tR, 'composite', t_end=math.log(E.MZ_IN),
                         dense=True)
    yM = sm.sol(math.log(E.MT_IN))
    Mh, Mt = E.invert(yM[4], yM[3])
    def scf(M):
        yy = sm.sol(math.log(M)); return E.invert(yy[4], yy[3])[1] - M
    Msc = brentq(scf, 140, 240)
    return dict(x=x, Lam=Lam, mR=math.exp(tR), gL=gL, g4=g4, gS=gS, S=SS, Mh=Mh, Mt=Mt, Mt_sc=Msc,
                KL=1.0 / gL ** 2 - SS)

# S_max: K_L = 0 at n = 2
g0 = np.array([math.log(2.7e13), math.log(1.2e18 / 2.7e13), 4 * PI / 0.513 ** 2])
r = hyb_eval(2.0, None, g0, tie=True)
Smax = r['S']
log('S_max (K_L = 0 at n = 2): S = %.4f  Lam = %.4e  gS = %.5f  mR = %.4e   [record: 3.7995, 1.215e18, 0.5130]' %
    (Smax, r['Lam'], r['gS'], r['mR']))
cache = {}
def fM(n):
    rr = hyb_eval(n, Smax, cache.get('x', r['x'])); cache['x'] = rr['x']; cache[n] = rr
    return rr['Mh'] - E.MH_IN
for n in (1.5, 2.0, 2.5):
    rr = hyb_eval(n, Smax, r['x'])
    log('  scan n=%.2f: Mh=%.2f Mt=%.2f Lam=%.4e' % (n, rr['Mh'], rr['Mt'], rr['Lam']))
ns = brentq(fM, 2.0, 2.4, xtol=1e-7)
rr = cache[ns]
log('HYBRID phi=1 (1/a): n*=%.4f Mt(fixed)=%.2f Mt(self-consistent)=%.2f Lam=%.4e gS=%.4f mR=%.3e K_L=%.1e' %
    (ns, rr['Mt'], rr['Mt_sc'], rr['Lam'], rr['gS'], rr['mR'], rr['KL']))
log('RECORD: n*=2.1874 Mt=186.20 Lam=1.215e18 gS=0.5130 mR ~2.6-2.8e13')

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P_hybrid_LR_output.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
