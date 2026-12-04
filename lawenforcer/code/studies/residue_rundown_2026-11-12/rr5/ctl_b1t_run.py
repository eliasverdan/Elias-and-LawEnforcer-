"""RR5 control CTL-B1T (protocol s.6): B1T's code in the old content.
ctl_b1t_lib.py is a copy of b1_tolerance_2026-11-10/b1t/b1t_lib.py with one path line changed. The tolerance loop
below is copied from b1t_run.py (mode 'tol', with its deviations D1 a, b). Usage: python ctl_b1t_run.py"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ctl_b1t_lib import B1T, SETS, HERE, LB, MR

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time(); b = B1T().setup_metric(); u = b.u; DIRS = b.directions()
d = np.load(HERE.parents[1] / 'b1_tolerance_2026-11-10' / 'b1t' / 'metric_and_directions.npz')
names = [str(x) for x in d['names']]; j = names.index('-e17'); e_saved = d['dirs'][j]; e_new = dict(DIRS)['-e17']
print(f'loaded in {time.time() - t0:.0f} s; |M - M_saved|/|M_saved| {np.abs(b.M - d["M"]).max() / np.abs(d["M"]).max():.1e}; '
      f'|e_new - e_saved| for -e17 {np.abs(e_new - e_saved).max():.1e} (the saved vector is used)', flush=True)

# (b) the metric solved on E against the saved M restricted to E
Q = b.Q; n = Q.shape[1]
GE = np.einsum('ma,mkl,kb,lc->abc', Q, b.Gm, Q, Q, optimize=True)
pairs = [(a, c) for a in range(n) for c in range(a, n)]
Bp = np.zeros((len(pairs), n, n))
for p, (a, c) in enumerate(pairs):
    Bp[p, a, c] = 1.0; Bp[p, c, a] = 1.0
AtA = np.zeros((len(pairs), len(pairs)))
for l in range(n):
    T = Bp @ GE[:, :, l]; D = (T - T.transpose(0, 2, 1)).reshape(len(pairs), n * n); AtA += D @ D.T
w, V = np.linalg.eigh(0.5 * AtA); ME = np.einsum('p,pab->ab', V[:, 0], Bp)
ME *= np.sign(np.trace(ME)); MEs = Q.T @ d['M'] @ Q
sc = np.trace(MEs) / np.trace(ME)
print(f'(b) E-solve (dim E {n}): sqrt of the three smallest eigenvalues of the normal matrix {np.sqrt(abs(w[0])):.2e}, '
      f'{np.sqrt(abs(w[1])):.2e}, {np.sqrt(abs(w[2])):.2e}; |scale x M_E - Q^T M_saved Q| / max {np.abs(sc * ME - MEs).max() / np.abs(MEs).max():.1e}', flush=True)

# (a) K-0 at W and the tolerance along -e17
name = 'W'; lamN, fm, pat = SETS[name]; eps0 = 1e-6; rng = np.random.default_rng(900); carried = []
t0 = time.time(); o = b.outcome(lamN, e_saved, 0.0, fm, pat, [], np.random.default_rng(1))
print(f"K-0 W: {o['out']} mu* {o.get('mustar')} x_D5 {o.get('xD5')} sec {time.time() - t0:.1f} (recorded: D5-FIRST mu* 70256164355060.37 "
      f"x_D5 4.958192318785549)", flush=True)
e = e_saved; dn = '-e17'
t0 = time.time(); trail = []; lo = None; hi = None
eps = 1e-4
while eps <= 10.0 * (1 + 1e-9):
    o = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o))
    if o['out'] == 'D5-FIRST':
        lo = (eps, o); eps *= 10.0
    elif lo is None and eps > eps0 * (1 + 1e-9):
        top = eps; eps = eps0; hi_top = (top, o); found = False
        while eps < top * (1 - 1e-9):
            o2 = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o2))
            if o2['out'] == 'D5-FIRST':
                lo = (eps, o2); eps *= 10.0
            else:
                hi = (eps, o2); found = True; break
        if not found:
            hi = hi_top
        break
    else:
        hi = (eps, o); break
if lo is not None and hi is not None:
    a, c = math.log(lo[0]), math.log(hi[0])
    for _ in range(3):
        mid = math.exp(0.5 * (a + c)); o = b.outcome(lamN, e, mid, fm, pat, carried, rng); trail.append((mid, o))
        if o['out'] == 'D5-FIRST':
            a = math.log(mid); lo = (mid, o)
        else:
            c = math.log(mid); hi = (mid, o)
print(f"W {dn}: eps* {lo[0] if lo else None} first fail {None if hi is None else (hi[0], hi[1]['out'], hi[1].get('label'), hi[1].get('sig'))} "
      f"mu* {lo[1].get('mustar') if lo else None} runs {len(trail)} sec {time.time() - t0:.1f}", flush=True)
print('trail', [(x, o['out']) for x, o in trail])
print("recorded (tol_W_w0_run2_output.txt l.12): eps* 0.003162277660168382 first fail ('NOT-D5', 'PHI', 'R0z_L0z_P1_s18') mu* 68381740665745.555 runs 6")
