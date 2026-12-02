"""Auditor P: (1) reproduce Test C.1 (spectral gauge + Yukawa relations at Lambda, quartics = 0 at k_tr = reduced
Planck mass; record: n* = 2.5796, M_t = 176.85 GeV, fixed-scale inversion) and (2) the SM-alone multiple-point
numbers quoted in RS l.2575-2576 (M_t = 172.47, M_h = 128.58 GeV at the reduced Planck mass)."""
import os, sys, math
import numpy as np
from scipy.optimize import fsolve, brentq
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import P_sm_rge as SM
import P_ps_engine as E
PI = math.pi
out = []
def log(s):
    print(s, flush=True); out.append(s)

KTR = E.MPL_RED
def up_frozen(t, y, coef):
    d = E.ps_beta(t, y, coef, 2); d[6] = d[7] = d[8] = 0.0
    return d

def c1_run(x, n, t_end, dense=False):
    tR, u, aU = x
    g = math.sqrt(4 * PI / aU)
    yL = [g, g, g] + E.bc_spectral(g, n)
    yL[6] = yL[7] = yL[8] = 0.0
    coef = E.COEF['composite']
    up = E.ivp(up_frozen, tR + u, math.log(KTR), yL, args=(coef,))
    yk = list(up.y[:, -1]); yk[6] = yk[7] = yk[8] = 0.0
    dn = E.ivp(E.ps_beta, math.log(KTR), tR, yk, args=(coef, 2))
    yps = dn.y[:, -1]
    sm = solve_ivp(lambda t, y: SM.beta_sm(t, y, 2), (tR, t_end), E.match(yps), method='DOP853', rtol=1e-10,
                   atol=1e-12, dense_output=dense)
    return yps, sm

def c1_eval(n, guess):
    res = lambda x: 4 * PI / c1_run(x, n, math.log(E.MT_IN))[1].y[:3, -1] ** 2 - E.targets()
    x = fsolve(res, guess, xtol=1e-13)
    if np.max(np.abs(res(x))) > 1e-7:
        raise RuntimeError('C1 gauge fit failed')
    yps, sm = c1_run(x, n, math.log(E.MZ_IN), dense=True)
    yM = sm.sol(math.log(E.MT_IN))
    Mh, Mt = E.invert(yM[4], yM[3])
    scf = lambda M: E.invert(sm.sol(math.log(M))[4], sm.sol(math.log(M))[3])[1] - M
    return x, Mh, Mt, brentq(scf, 140, 230), yps

g0 = E.one_loop_guess()
cache = {'x': g0}
def f(n):
    x, Mh, Mt, Msc, yps = c1_eval(n, cache['x']); cache['x'] = x; cache[n] = (x, Mh, Mt, Msc, yps)
    return Mh - E.MH_IN
for n in (2.0, 2.5, 3.0):
    log('C1 scan n=%.2f: Mh=%.2f Mt=%.2f' % (n, f(n) + E.MH_IN, cache[n][2]))
ns = brentq(f, 2.4, 2.8, xtol=1e-7)
x, Mh, Mt, Msc, yps = cache[ns]
log('C1 FIT: n*=%.4f Mt(fixed)=%.2f Mt(self-consistent)=%.2f mR=%.4e Lam=%.4e   [record: n*=2.5796, Mt=176.85]' %
    (ns, Mt, Msc, math.exp(x[0]), math.exp(x[0] + x[1])))

# (2) SM-alone multiple point at the reduced Planck mass: lambda(k) = 0 and beta_lambda(k) = 0 (two-loop SM betas),
#     M_t and M_h both outputs, couplings at mu = M_t from Buttazzo (self-consistent in M_t).
def smmpp(k, loops=2):
    def res(p):
        Mt, Mh = p
        y = SM.run(SM.couplings_at_mt(Mt=Mt, Mh=Mh, a3=E.AS_IN, MW=E.MW_IN), Mt, k, loops)
        return [y[4] * 1e2, SM.beta_sm(0, y, loops)[4] * 1e4]
    return fsolve(res, [172.5, 128.5], xtol=1e-12)
for k, lab in ((E.MPL_RED, 'reduced M_Pl'), (1.2209e19, 'M_Pl')):
    Mt, Mh = smmpp(k)
    log('SM multiple point at %s (2-loop beta): M_t = %.2f  M_h = %.2f' % (lab, Mt, Mh))
log('RECORD (RS l.2575, Test M note 4): SM alone at reduced M_Pl: M_t = 172.47, M_h = 128.58; RS l.2611 quotes '
    '172.62 -> 174.21 GeV between reduced and unreduced M_Pl (T4)')
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P_testC1_smmpp_output.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
