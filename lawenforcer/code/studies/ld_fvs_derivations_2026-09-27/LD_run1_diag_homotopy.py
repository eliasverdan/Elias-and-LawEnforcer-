"""Diagnostic (not decisive): why does the legs-off (eps = 0) LD model fail to solve in run 1? Homotopy from Test M's
solved LRT point: tau in [0, 1] interpolates the content entry (b, bab and the carrier data) from LRT/composite to
LD/(10,1,3); eps stays 0. Prints only convergence information and the legs-off state."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, time
sys.path.insert(0, str(_REPO / "code/scripts"))
import ld_run as L
import numpy as np
E, M, J, C = L.E, L.M, L.J, L.C

g0 = M.content_guess('LRT', log=lambda *a: None)
k1 = M.fit('LRT', {}, 'K-LD1', log=lambda *a: None, guess=g0)
s0 = L.solve_at('LRT', k1['n'], {}, g0)
u = np.array(s0['u'], float); Mt = s0['point']['Mt']; n = k1['n']
print('Test M point: n* = %.5f, u = %s, f(Lambda) = %.4f' % (n, np.round(u, 4).tolist(), u[5]))
bL, babL = E.ps_gauge_coeffs(E.FERMIONS_PS, M.SC_LRT)
bD, babD = E.ps_gauge_coeffs(E.FERMIONS_PS, L.SC_LD)
comp = E.CONTENTS['composite']
keys = ['cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR']
for tau in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
    new = dict(comp)
    for k in keys:
        new[k] = (1 - tau) * comp[k] + tau * L.CARRIER[k]
    new['b'] = (1 - tau) * bL + tau * bD
    new['bab'] = (1 - tau) * babL + tau * babD
    orig = E.CONTENTS['composite']
    E.CONTENTS['composite'] = new
    E.ps_rhs = L.ld_rhs
    L.S.update(active=True, variant='R', eps=0.0)
    try:
        c = C.cfg_pl(n_target=float(n))
        c['Mt_in'] = Mt
        # f scales as 1/cW at fixed M_N and m_R
        ug = u.copy()
        t = time.time()
        s = C.solve_Q(c, ug)
        if not s['ok']:
            ug2 = u.copy(); ug2[5] *= comp['cW'] / new['cW'] if tau == 0 else 1.0
            s = C.solve_Q(c, ug2)
        if s['ok']:
            u = np.array(s['u'], float); Mt = s['point']['Mt']
            print('tau %.1f: solved (%.0f s)  m_R %.3e  Lambda %.3e  f(Lambda) %.4f  M_h %.2f  (legs off)'
                  % (tau, time.time() - t, math.exp(u[0]), math.exp(u[0] + u[1]), u[5], s['point']['Mh']))
        else:
            print('tau %.1f: FAILED (%s); residuals %s' % (tau, s['message'][:80], np.round(s['res'], 4).tolist()))
            break
    finally:
        E.CONTENTS['composite'] = orig
        E.ps_rhs = L.ORIG['ps_rhs']
        L.S.clear(); L.S.update(L.S_DEFAULT)
print('restored', L.restored_ok())
