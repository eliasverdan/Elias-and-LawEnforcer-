"""Priority 2: the weak-coupling threshold in f (r = f/g_R) above which D5 stops being the first flat direction.
Leading log at weak coupling (lambda_N -> 0, couplings fixed): going down from a shape-blind start, V(n) = lambda_N/4
- beta_V(n) eps, so the first direction to go flat maximises beta_V(n) at c = 0, i.e. the gauge box minus the Yukawa
boxes, 16 pi^2 beta_V(n) = 3/2 Tr[(M_V^2(n))^2] - sum_fam Tr[(M M^+)^2](n) (- the Dirac and mixed boxes).
D5 is first iff it maximises beta_V on the unit sphere; equivalently V'(n) = beta_V(D5) - beta_V(n) >= 0, i.e. the
quartic c' = -beta_c(0) + 4 beta_V(D5) c_N (c_N . I = 1/4 on the sphere) has min V' = 0 at D5.
Checks per f: the probes, the spherical Hessian of V' at D5 (local), and GL-S's multistart (global) at chosen f.
Usage: python rz_threshold.py <pattern D|S|ZF> <gauge scale GeV> [multistart f values, comma separated]"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, time, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import rz_common as R

pat = sys.argv[1]; mu = float(sys.argv[2])
ms_f = [float(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 and sys.argv[3] else []
S, pnames, PI_, probes = R.engine()
RB = R.RBeta(S)
gauge = R.Gauge()
g2 = gauge.g2(math.log(mu))
gR = math.sqrt(g2[2])
if pat in ('D', 'S'):
    fit = R.gr.fit_F(0.5); y3, s3 = fit['y'], fit['s']
else:                                     # Z-F: y_3, s_3 at m_R from the pole-ratio trajectory at Lambda_b = 2.4e18
    y3, s3 = float(sys.argv[4]), float(sys.argv[5])
fams = (0, 1, 2) if pat == 'D' else (2,)


def cLL(f):
    Y = np.zeros((3, 3))
    for i in fams:
        Y[i, 0] = f
    Y[2, 1] = y3; Y[2, 2] = s3
    tS, tG, tF, tA = RB.terms(np.zeros(S.K), g2, Y)
    b = tG + tF                           # 16 pi^2 beta_c at c = 0
    bD5 = float(b @ S.vD5)
    return -b + 4.0 * bD5 * S.cN, b, bD5


iD = [j for j, nm in enumerate(pnames) if nm not in ('D5_R', 'D5_L')]


def probe_gap(f):
    """min over probes (not D5) of V'(n) = beta(D5) - beta(n); negative -> some probe goes flat before D5."""
    cp, b, bD5 = cLL(f)
    v = PI_ @ cp
    j = min(iD, key=lambda k: v[k])
    return float(v[j]), pnames[j]


def hess(f):
    cp, b, bD5 = cLL(f)
    return S.sph_hess_min(cp)


out = dict(pattern=pat, mu=mu, g=[math.sqrt(x) for x in g2], y3=y3, s3=s3, scan=[])
print(f'pattern {pat}, gauge couplings at {mu:.3e}: g4 {math.sqrt(g2[0]):.5f}, gR {gR:.5f}; y3 {y3:.5f}, s3 {s3:.5f}',
      flush=True)
for f in [0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 1.7, 2.0, 2.5, 3.0]:
    gap, nm = probe_gap(f); h = hess(f)
    cp, b, bD5 = cLL(f)
    out['scan'].append(dict(f=f, r=f / gR, probe_gap=gap, probe=nm, sph_hess_min=h, beta_D5=bD5))
    print(f'  f {f:5.2f} (r {f / gR:5.2f}): 16pi^2 beta_V(D5) {bD5:+.5f}; min probe gap {gap:+.5f} ({nm}); '
          f'spherical Hessian min at D5 {h:+.5f}', flush=True)
# thresholds
fs = [x['f'] for x in out['scan']]
for key, fun in (('probe', lambda f: probe_gap(f)[0]), ('hess', hess)):
    vals = [fun(f) for f in fs]
    thr = None
    for a, bb, va, vb in zip(fs[:-1], fs[1:], vals[:-1], vals[1:]):
        if va >= -1e-12 and vb < -1e-12:
            thr = brentq(fun, a, bb, xtol=1e-6) if va > 0 else a
            break
    out[f'f_star_{key}'] = thr
    print(f'  threshold from {key}: f* = {thr} (r* = {thr / gR if thr else None})', flush=True)
# global multistart at chosen f (GL-S's starts and L-BFGS)
for f in ms_f:
    t0 = time.time()
    cp, b, bD5 = cLL(f)
    fv = R.gr.FastVS(S, cp)
    rng = np.random.default_rng(77)
    starts = list(S.sp.values()) + list(R.gr.sigma_starts(S).values()) + [rng.normal(size=S.C.n) for _ in range(16)]
    pol = R.gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
    vbest, xbest = pol[0]
    info = R.gr.orbit_info_S(S, xbest)
    rec = dict(f=f, r=f / gR, minVprime=float(vbest), info=info, isD5=bool(R.gr.is_D5_S(info)), sec=round(time.time() - t0, 1))
    out.setdefault('multistart', []).append(rec)
    print(f'  multistart f {f}: min V\' = {vbest:+.6e}, D5 strict {rec["isD5"]}, orbit {info}, {rec["sec"]} s', flush=True)
json.dump(out, open(HERE / f'rz_threshold_{pat}_{mu:.0e}.json', 'w'), indent=1, default=float)
