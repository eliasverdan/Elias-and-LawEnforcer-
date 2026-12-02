"""Referee check 1a: one-sided certificates on all 48 verdict-set starts at R = 1 (full flow, Lambda_c = 1e16, (0.5, D)).
For each start: the referee's own integration (DOP853) of the full flow; x_D5 = the first x at which V(D5_R) or
V(D5_L) reaches zero (exact values on the trajectory); then at x_c = 1.002 x_exit(recorded) a negative direction is
looked for with the referee's own search. A unit vector with V < 0 at a point where V(D5) > 0 PROVES that D5 is not
the first flat direction (given the flow). Also: an early-exit probe at 0.98 x_exit (a negative value there would be
a late recorded exit, as in D10). Usage: python ref_cert.py <W> <isig>"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from ref_common import Ref, verdict_starts, partC_rows, HERE
sys.stdout.reconfigure(encoding='utf-8')
W = sys.argv[1]; isig = int(sys.argv[2]); R = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
u = Ref(); rng = np.random.default_rng(31415 + isig)
starts, meta = verdict_starts(W, isig)
rec = {r['i']: r for r in partC_rows() if r['W'] == W and r['isig'] == isig and r['R'] == R and r['pattern'] == 'D'}
Lc = 1e16; su = u.gauge_yukawa(Lc); L = math.log(Lc / 4.518e13)
iD5 = [u.spnames.index('D5_R'), u.spnames.index('D5_L')]
ID5 = u.LibI[iD5]
out = []
for i, c0 in enumerate(starts):
    t0 = time.time(); r = rec[i]; xe = r['x_exit']
    sol = u.flow_full(R * c0, Lc, su, xmax=min(L, 40 * xe))
    xend = sol.t[-1]
    cf = lambda x: sol.sol(x)
    # D5 crossing
    xs = np.linspace(0, xend, 4001); vD = np.array([(ID5 @ cf(x)).min() for x in xs])
    k = np.nonzero(vD <= 0)[0]
    if len(k) and k[0] > 0:
        xD5 = brentq(lambda x: (ID5 @ cf(x)).min(), xs[k[0] - 1], xs[k[0]], xtol=1e-12 * xend)
    elif len(k):
        xD5 = 0.0
    else:
        xD5 = math.inf
    res = dict(W=W, isig=isig, i=i, R=R, recorded=(r['label'], r['sig']), x_exit_rec=xe, x_D5=xD5, xend=float(xend),
               cnorm0=float(np.linalg.norm(c0)), ratio_xD5_xexit=(xD5 / xe if math.isfinite(xD5) else None))
    # certificate at x_c
    for fac in (1.002, 1.01, 1.05):
        xc = fac * xe; c = u.norm_c(cf(xc))
        S = np.vstack([u.lib_starts(c, 24), u.spS, rng.normal(size=(29, u.n))])
        v, x, _ = u.neg_search(c, S, iters=300, stop=-1e-6)
        if v < -1e-6:
            break
    vD5c = float((ID5 @ c).min())
    res.update(cert_fac=fac, cert_V=v, cert_VD5=vD5c, certified_not_D5=bool(v < -1e-6 and vD5c > 0))
    if v < 0:
        pv, px = u.polish(c, x)
        lab, sig, info = u.label(px)
        res.update(cert_label=lab, cert_sig=sig, cert_polV=float(pv), cert_info={k_: info[k_] for k_ in ('normR', 'normL', 'normP', 'stab', 'rankR', 'rankL')})
    # early-exit probe at 0.98 x_exit
    c = u.norm_c(cf(0.98 * xe))
    S = np.vstack([u.lib_starts(c, 24), u.spS, rng.normal(size=(13, u.n))] + ([x[None, :]] if v < 0 else []))
    v2, x2, _ = u.neg_search(c, S, iters=120, stop=-1e-6)
    res.update(early_V=v2, early_negative=bool(v2 < -1e-6), sec=round(time.time() - t0, 1))
    if v2 < -1e-6:
        lab2, sig2, _ = u.label(u.polish(c, x2)[1]); res.update(early_label=lab2, early_sig=sig2)
    out.append(res)
    print(f"{W}/{isig} #{i}: rec {r['label']} {r['sig']} x_exit {xe:.5g} | x_D5/x_exit {res['ratio_xD5_xexit']} | cert at {fac}: V {v:.2e}, V(D5) {vD5c:.2e}, "
          f"{res.get('cert_label')} {res.get('cert_sig')} -> not-D5 certified {res['certified_not_D5']} | early probe 0.98: {v2:.2e} {'NEGATIVE ' + res.get('early_sig', '') if v2 < -1e-6 else 'positive'} | sec {res['sec']}", flush=True)
json.dump(out, open(HERE / f'ref_cert_{W}_{isig}_R{R:g}.json', 'w'))
n = len(out)
print(f"SUMMARY {W}/{isig} R {R:g}: certified not-D5 {sum(o['certified_not_D5'] for o in out)} of {n}; signature agrees with the record "
      f"{sum(o.get('cert_sig') == o['recorded'][1] for o in out)} of {n}; early-exit probes negative {sum(o['early_negative'] for o in out)} of {n}")
