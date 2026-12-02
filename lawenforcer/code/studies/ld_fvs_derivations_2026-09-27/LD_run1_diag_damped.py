"""Diagnostic (not decisive, eps = 0): the M_t self-consistency iteration at tau = 0.7 -> 0.8 of the content homotopy."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts"))
import ld_run as L
import numpy as np
E, M, J, C = L.E, L.M, L.J, L.C
g0 = M.content_guess('LRT', log=lambda *a: None)
k1 = M.fit('LRT', {}, 'K-LD1', log=lambda *a: None, guess=g0)
s0 = L.solve_at('LRT', k1['n'], {}, g0)
u = np.array(s0['u'], float); Mt = s0['point']['Mt']; n = k1['n']
bL, babL = E.ps_gauge_coeffs(E.FERMIONS_PS, M.SC_LRT)
bD, babD = E.ps_gauge_coeffs(E.FERMIONS_PS, L.SC_LD)
comp = E.CONTENTS['composite']
keys = ['cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR']


def install(tau):
    new = dict(comp)
    for k in keys:
        new[k] = (1 - tau) * comp[k] + tau * L.CARRIER[k]
    new['b'] = (1 - tau) * bL + tau * bD
    new['bab'] = (1 - tau) * babL + tau * babD
    E.CONTENTS['composite'] = new
    E.ps_rhs = L.ld_rhs
    L.S.update(active=True, variant='R', eps=0.0)


try:
    for tau in [0.1 * i for i in range(8)] + [0.75, 0.8, 0.85, 0.9, 0.95, 1.0]:
        install(tau)
        c = C.cfg_pl(n_target=float(n)); c['Mt_in'] = Mt
        seq = []
        ok = False
        for it in range(60):
            s = C.solve(c, 'Q', u)
            if not s['ok']:
                print('tau %.2f it %d: inner solve failed (%s)' % (tau, it, s['message'][:60])); break
            Mn = s['point']['Mt']; seq.append(Mn)
            if abs(Mn - c['Mt_in']) < 1e-6:
                ok = True; break
            c = dict(c); c['Mt_in'] = 0.5 * (c['Mt_in'] + Mn)      # damped
            u = s['u']
        if ok:
            u = np.array(s['u'], float); Mt = s['point']['Mt']
            print('tau %.2f: converged in %d damped iterations; f(Lambda) %.4f; last M_t steps %s'
                  % (tau, len(seq), u[5], np.round(seq[-3:], 4).tolist()))
        else:
            print('tau %.2f: not converged; M_t sequence tail %s' % (tau, np.round(seq[-8:], 4).tolist()))
            break
finally:
    E.CONTENTS['composite'] = comp
    E.ps_rhs = L.ORIG['ps_rhs']
    L.S.clear(); L.S.update(L.S_DEFAULT)
print('restored', L.restored_ok())
