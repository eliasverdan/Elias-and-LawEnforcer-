"""Test IRU: check of deviation D1. For labelled Part B starts, repeat the flow and apply the FROZEN global
minimiser (W1's 11 special starts + 32 Gaussian, gtol 1e-10, ftol 1e-14) at the last positive point tau_lo and at
the exit tau. PASS for a start iff the frozen minimum is > 0 at tau_lo, <= 1e-3 (relative) at tau, and the frozen
minimiser at tau carries the recorded label and signature. Usage: python iru_d1check.py [n_per_ensemble]"""
import sys, json, time
import numpy as np
from scipy.integrate import solve_ivp
from iru_lib import IRU, A0, HERE

sys.stdout.reconfigure(encoding='utf-8')
NPER = int(sys.argv[1]) if len(sys.argv) > 1 else 2
u = IRU(); rng = np.random.default_rng(4242)
def rhs(tau, z):
    ch = z[:-1]; b = u.beta(ch); a = ch @ b
    return np.append(-(b - a * ch) / A0, -a / A0)
npass = ntot = 0; out = []
for W, isig in (('E0', 0), ('E0', 1), ('E0', 2), ('E', 0), ('E', 1)):
    L = [json.loads(l) for l in open(HERE / f'partB_{W}_{isig}.jsonl', encoding='utf-8') if l.strip()]
    L = [r for r in L if not r.get('header') and r.get('exit')][:NPER]
    for r in L:
        t0 = time.time(); c0 = np.array(r['c0'])
        sol = solve_ivp(rhs, (0.0, 400.0), np.append(c0 / np.linalg.norm(c0), 0.0), method='LSODA', rtol=1e-10, atol=1e-13, dense_output=True)
        res = {}
        for name, tau in (('lo', r['exit']['tau_lo']), ('exit', r['exit']['tau'])):
            c = sol.sol(tau)[:-1]; c = c / np.abs(u.LibI @ c).mean()
            pol = u.gmin(c, 32, rng)
            lab, sig, _ = u.label(pol[0][1])
            res[name] = (float(pol[0][0]), lab, sig)
        ok = res['lo'][0] > 0 and res['exit'][0] <= 1e-3 and (res['exit'][1], res['exit'][2]) == (r['label'], r['sig'])
        ntot += 1; npass += ok
        out.append(dict(W=W, isig=isig, i=r['i'], recorded=(r['label'], r['sig']), frozen=res, ok=bool(ok)))
        print(f"{W}/{isig} #{r['i']}: recorded {r['label']} {r['sig']} | frozen at tau_lo {res['lo'][0]:.3e} | at exit {res['exit'][0]:.3e} {res['exit'][1]} {res['exit'][2]} | "
              f"{'PASS' if ok else 'FAIL'} | sec {time.time() - t0:.0f}", flush=True)
print(f'D1 check: {npass} of {ntot} pass')
json.dump(out, open(HERE / 'd1check.json', 'w'))
