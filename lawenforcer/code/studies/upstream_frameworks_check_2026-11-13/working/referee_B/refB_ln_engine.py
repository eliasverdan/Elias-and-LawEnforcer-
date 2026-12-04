"""Referee B, Check LN, engine checks. Imports the record's glw_lib READ-ONLY (no bytecode, nothing written there).
Does NOT import ln_common.py.
 [1] Step 1 with a different integrator (LSODA, tighter tolerances) and my own zero search for the D5 quartic:
     ln(Lambda_b/mu*) and Lambda_b/M_WR against the stored values. (The beta function is still the record's: this
     tests the integration and the zero search, not the beta function.)
 [2] Response for time GAINED at strong coupling (ln_step2c only ran time lost): the norm's one-loop rate is
     multiplied by s < 1 while lam_eff(P) > lam1, so the time spent above lam1 grows from T1 = 1/(b1 lam1) to T1/s.
     E = T1 (1/s - 1) extra e-folds. dL against E.
Run: python -E refB_ln_engine.py > refB_ln_engine_output.txt
"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent.parent.parent
GLW = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.append(str(GLW))
import glw_lib as L
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

K16 = 16 * math.pi ** 2
B1 = 2 * 256 / K16
W = L.GLW('sigma')
cN = np.asarray(W.S.cN, float); vD5 = np.asarray(W.vD5, float); nn = float(cN @ cN)
lamP = lambda c: float(c @ cN) / nn
d = json.load(open(GLW / 'glw_windows.json'))
st = {(tuple(r['case']), r['fit']): r['window'] for r in d['rows']}
print('number of stored window combinations:', len(st), '; stored points per combination: pt_LO, pt_Lc, pt_HI')
allr = [w[k]['Lb_over_MWR'] for w in st.values() for k in ('pt_LO', 'pt_Lc', 'pt_HI') if k in w and w[k]]
print(f'stored Lb_over_MWR over all {len(allr)} stored points: min {min(allr):.4f}, max {max(allr):.4f}')


def down(su, Lb, lN=1e4, s=1.0, lam1=None, method='RK45', rtol=1e-9, atol=1e-13):
    def rhs(t, c):
        b = W.FB.beta(c, su.sol(t))
        if lam1 is not None:
            x = lamP(c)
            if x > lam1:
                b = b + (s - 1.0) * B1 * x * x * cN
        return b
    t0, t1 = math.log(Lb), math.log(L.MR)
    return solve_ivp(rhs, (t0, t1), lN * cN, method=method, rtol=rtol, atol=atol, t_eval=np.linspace(t0, t1, 400),
                     dense_output=True)


def gw(sd, su, Lb):
    r = W.method1(sd, su)
    if r is None or not (r['B'] > 0) or 'MWR' not in r:
        return None
    return r


PTS = [((1e-5, 'H'), 'F:0.5', 'pt_Lc'), ((0.5681, 'D'), 'F:0.5', 'pt_Lc'), ((1e-5, 'H'), "F':0.5", 'pt_HI')]
print('\n[1] Step 1 with LSODA (rtol 1e-11) and my own zero search')
ctx = {}
for case, fit, key in PTS:
    w = st[(case, fit)]; p = w[key]; Lb = p.get('Lb', w.get('L_c'))
    su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
    ctx[(case, fit, key)] = (su, Lb)
    sd = down(su, Lb, method='LSODA', rtol=1e-11, atol=1e-14)
    f = lambda t: float(sd.sol(t) @ vD5)
    ts = np.linspace(math.log(Lb), math.log(L.MR), 4001)
    tstar = None
    for a, b in zip(ts[:-1], ts[1:]):
        if f(a) > 0 and f(b) <= 0:
            tstar = brentq(f, b, a, xtol=1e-13); break
    r = gw(sd, su, Lb)
    print(f'  {case} {fit} {key}: status {sd.status}; my zero: ln(Lambda_b/mu*) = {math.log(Lb) - tstar:.4f}; engine method1 on my trajectory: '
          f'ln(Lambda_b/mu*) = {math.log(Lb / r["mustar"]):.4f}, Lambda_b/M_WR = {Lb / r["MWR"]:.4f} (stored {p["Lb_over_MWR"]:.4f})')

print('\n[2] response for time gained at strong coupling (norm rate x s above lam1)')
out = []
for case, fit, key in PTS[:2]:
    su, Lb = ctx[(case, fit, key)]
    base = gw(down(su, Lb), su, Lb); L0 = math.log(Lb / base['MWR'])
    print(f'  {case} {fit} {key}: L0 = {L0:.4f}')
    for lam1 in (1.0, 8.8887):
        T1 = 1 / (B1 * lam1)
        for E in (-0.5 * T1, 0.1, 0.3, 1.0, 2.0, 3.73, 4.92):
            s = T1 / (T1 + E)
            try:
                sd = down(su, Lb, s=s, lam1=lam1)
                r = gw(sd, su, Lb)
            except Exception as ex:
                print(f'    lam1 = {lam1}, E = {E:+.3f}: failed ({ex})'); continue
            if r is None:
                # no D5 zero above m_R: report where the D5 quartic stands at m_R
                print(f'    lam1 = {lam1}, E = {E:+.3f} (s = {s:.4f}): no method-1 point above m_R '
                      f'(integration status {sd.status}; D5 quartic at the end {float(sd.y[:, -1] @ vD5):+.3e}, lam_eff(P) at the end {lamP(sd.y[:, -1]):.3f})')
                continue
            Lr = math.log(Lb / r['MWR']); dL = Lr - L0
            print(f'    lam1 = {lam1}, E = {E:+.3f} (s = {s:.4f}): Lambda_b/M_WR = {Lb / r["MWR"]:.2f}, dL = {dL:+.4f} ({100 * dL / L0:+.1f} %), response dL/E = {dL / E:.3f}')
            out.append(dict(case=list(case), fit=fit, lam1=lam1, E=E, s=s, dL=dL, L0=L0))
json.dump(out, open(HERE / 'refB_ln_engine_output.json', 'w'), indent=1)
