"""Referee GL-HS item 2, the domain's edge: the strip between the last admissible map node (s = 1.35) and the true
admissibility edge is outside every interpolant's support, and the model-G family's large-s end (tan b ~ 0.011-0.014)
runs into it. Exact evaluations only:
(a) the admissibility edge s_edge(y) at Lambda_b (bisection on the up-run), and the small-y corner (y < 0.05);
(b) the family there: at fixed s in [1.25, s_edge), the exact root in y of R_G (the sigma-dominated branch), with the
    S1 margin, |E| and the two-field part 4 (Lam_h - K^2 / 4B).
Usage: python r_edge.py <setting> <point> <sig> -> printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

SET, PT, SIG = sys.argv[1], sys.argv[2], int(sys.argv[3])
fm = float(SET.split('_')[0][:-1]); pat = SET.split('_')[0][-1]
mp = np.load(R.GLHS / 'maps' / f'{SET}_B1.npz', allow_pickle=True)
combos = mp['combos']; k = {'LO': 0, 'Lc': 1, 'HI': 2, 'SC': 0}[PT] if len(combos) == 3 else 0
Lb = float(combos[k][0])
mend, g0, yt = R.MR, None, R.YT
if SET.endswith('_sc'):
    for kk in range(3):
        d = json.load(open(R.GLMF / 'glw' / 'glw_thr_out' / f'worker{kk}.json'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) == (fm, pat):
                scd = c['sc']
    mend = scd['mu_m']; g0 = {'4': scd['g4_match'], 'L': scd['gL_match'], 'R': scd['gL_match']}; yt = scd['yt_match']
P = R.Ref(fast=True); c0 = P.c0(1e4, 1.0, 1.0)
XD, YD = R.branch(SIG)
print(f'{SET} {PT} sig {SIG:+d}: Lambda_b {Lb:.4e}', flush=True)

def adm(y, s):
    return P.up(fm, pat, y, s, Lb, g0=g0, mR=mend)[1]
for y in (0.01, 0.05, 0.3, 0.6):
    lo, hi = 1.0, 2.0
    if not adm(y, lo):
        print(f'  y {y}: s = 1.0 already inadmissible'); continue
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if adm(y, mid):
            lo = mid
        else:
            hi = mid
    print(f'(a) y {y}: admissible up to s_edge = {lo:.5f}', flush=True)
    if y == 0.01:
        s_edge_small = lo
need = yt * math.sqrt(12.0)
print(f'(a) a root with y < 0.05 needs cb |kq s su| ~ y_t, i.e. s >= {need:.4f}/(cb |su|) >= {need:.4f}: '
      f'{"impossible" if s_edge_small < need else "possible"} below the small-y edge s_edge = {s_edge_small:.4f}', flush=True)

def ex(y, s, full=False):
    su, ok = P.up(fm, pat, y, s, Lb, g0=g0, mR=mend)
    if not ok:
        return None
    sd = P.down(su, c0, Lb, mR=mend, nsave=200)
    cm = sd.sol(math.log(mend))
    Mu, Md, _ = P.blocks(cm)
    return dict(Mu=np.real(Mu), Md=np.real(Md), cm=cm, su=su, sd=sd)

def RG(y, s):
    f = R.fit_G(y, s, SIG)
    if f is None:
        return None
    e = ex(y, s)
    if e is None:
        return None
    w, U = np.linalg.eigh(e['Mu']); u0 = U[:, 0]
    return f['cb'] * abs(y * u0[0] + R.KQ * s * u0[1]) - yt

t0 = time.time()
for s in (1.25, 1.30, 1.35, 1.38, 1.41, 1.44, 1.47, 1.50, 1.53, 1.56, 1.59):
    # bracket the sigma-dominated root in y on a coarse exact scan
    ys = np.linspace(0.02, 0.9, 23); vals = []
    for y in ys:
        try:
            vals.append(RG(y, s))
        except Exception:
            vals.append(None)
    roots = []
    for (y1, v1), (y2, v2) in zip(zip(ys, vals), zip(ys[1:], vals[1:])):
        if v1 is not None and v2 is not None and v1 * v2 < 0:
            try:
                roots.append(brentq(lambda yy: RG(yy, s), y1, y2, xtol=1e-11))
            except Exception:
                pass
    nadm = sum(v is None for v in vals)
    if not roots:
        print(f'(b) s {s:.2f}: no exact root of R_G for y in [0.02, 0.9] ({nadm} of 23 scan points inadmissible or no fit) ({time.time() - t0:.0f} s)', flush=True)
        continue
    for y in roots:
        e = ex(y, s); f = R.fit_G(y, s, SIG)
        w, U = np.linalg.eigh(e['Mu']); u0 = U[:, 0] * (1 if y * U[0, 0] + R.KQ * s * U[1, 0] > 0 else -1)
        LS = R.light_state(e['Mu'], e['Md'], u0, f['d'], f['sb'], f['cb'])
        wd = np.linalg.eigvalsh(e['Md'])
        rdir = P.real_dir(LS['h'][:2], LS['h'][2:])
        Lam = P.V4(e['cm'], rdir); K = LS['lam'] / 2
        gw = P.gw(e['sd'], e['su'], mR=mend)
        two = 4 * (Lam - K * K / (4 * gw['B']))
        MWR = None
        if gw.get('v'):
            M2 = P.C.mass2(gw['v'] * P.nD5, {0: gw['g']['4'], 1: gw['g']['L'], 2: gw['g']['R']}); MWR = math.sqrt(M2[18, 18]) / R.MR
        print(f"(b) s {s:.2f}: y {y:.5f} tan b {f['tb']:.5f} sigma share {u0[1] ** 2:.3f} | S1 {LS['S1']} margin {min(wd[0], w[1]) - LS['lam']:+.2e} "
              f"Delta_ii {w[0] - wd[0]:+.2e} |E| {LS['Enorm']:.1e} | Lam_h {Lam:.4f} K {K:.4f} B {gw['B']:.5f} two-field {two:+.4f} "
              f"M_WR/m_R {MWR if MWR is None else round(MWR, 3)} ({time.time() - t0:.0f} s)", flush=True)
print('done')
