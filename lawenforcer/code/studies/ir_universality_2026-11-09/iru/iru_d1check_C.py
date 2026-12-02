"""Test IRU: check of deviation D1 on Part C's verdict set (R = 1e4, central case). Every trajectory whose recorded
label is not OTHER decides the frozen word (SPLIT against UNIVERSAL-OTHER) and the D5 count, so each is repeated
and the FROZEN global minimiser (W1's 11 special starts + 32 Gaussian, gtol 1e-10, ftol 1e-14) is applied at
0.99 x_exit, 0.999 x_exit and x_exit (x = ln(Lambda_c/mu)). PASS iff the frozen minimum is > 0 at both earlier points,
<= 1e-3 (relative) at x_exit, and the frozen minimiser at x_exit carries the recorded label and signature.
Usage: python iru_d1check_C.py <worker> <nworkers>"""
import sys, json, time, math, glob
import numpy as np
from scipy.integrate import solve_ivp
from iru_lib import IRU, HERE

sys.stdout.reconfigure(encoding='utf-8')
worker = int(sys.argv[1]); nworkers = int(sys.argv[2])
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
Lc = 1.0e16; R = 1.0e4
u = IRU(); w = u.w; rng = np.random.default_rng(4343 + worker)
rows = []
for f in sorted(glob.glob(str(HERE / 'partC_w*.jsonl'))):
    rows += [json.loads(l) for l in open(f, encoding='utf-8') if l.strip()]
rows = [r for r in rows if r['R'] == R and r['Lc'] == Lc and r['pattern'] == 'D' and r['label'] != 'OTHER']
rows.sort(key=lambda r: (r['W'], r['isig'], r['i']))
fam0 = [{'f': 0.5, 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
su = w.run_up(MR, G0, fam0, Lc); tL = math.log(Lc); LL = tL - math.log(MR)
out = []
for k, r in enumerate(rows):
    if k % nworkers != worker:
        continue
    t0 = time.time()
    c0 = R * np.array(json.load(open(HERE / f"starts_{r['W']}_{r['isig']}.json"))['starts'][r['i']]['c0'])
    def rhs(x, c):
        g, fam = w.unpack(su.sol(tL - x)); return -w.beta_c(c, g, fam)
    xe = r['x_exit']
    sol = solve_ivp(rhs, (0.0, min(LL, 1.5 * xe)), c0, method='LSODA', rtol=1e-9, atol=1e-12 * np.linalg.norm(c0), dense_output=True)
    res = {}
    for name, x in (('0.99', 0.99 * xe), ('0.999', 0.999 * xe), ('exit', xe)):
        c = sol.sol(x); c = c / np.abs(u.LibI @ c).mean()
        pol = u.gmin(c, 32, rng)
        lab, sig, _ = u.label(pol[0][1])
        res[name] = (float(pol[0][0]), lab, sig)
    ok = res['0.99'][0] > 0 and res['0.999'][0] > 0 and res['exit'][0] <= 1e-3 and (res['exit'][1], res['exit'][2]) == (r['label'], r['sig'])
    out.append(dict(W=r['W'], isig=r['isig'], i=r['i'], recorded=(r['label'], r['sig']), frozen=res, ok=bool(ok)))
    print(f"{r['W']}/{r['isig']} #{r['i']}: recorded {r['label']} {r['sig']} | frozen at 0.99 {res['0.99'][0]:.3e} {res['0.99'][1]} {res['0.99'][2]} | "
          f"at 0.999 {res['0.999'][0]:.3e} {res['0.999'][1]} {res['0.999'][2]} | at exit {res['exit'][0]:.3e} {res['exit'][1]} {res['exit'][2]} | "
          f"{'PASS' if ok else 'FAIL'} | sec {time.time() - t0:.0f}", flush=True)
json.dump(out, open(HERE / f'd1check_C_w{worker}.json', 'w'))
print('worker', worker, 'done:', sum(o['ok'] for o in out), 'of', len(out), 'pass')
