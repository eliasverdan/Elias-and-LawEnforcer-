"""Referee GL-HS item 2 (and the generality part of item 1): the whole model-G family (all tan b, continuously) at
one point and branch, with exact refinement and the two-field part at every sampled family point.
- Brackets: the referee's own interpolant (Clough-Tocher, C1 piecewise cubic on the Delaunay triangulation of the
  ADMISSIBLE exact nodes of GL-HS's map, in (y, ln s); phi-sigma entry divided by y s) on a fine mesh; own conditions.
- Exact: the record's model with the fast up-run (PolyYukawa) and FastBeta down-run (validated in r_item1/r_item8),
  the referee's own blocks, fit, light state, S1 test (full 4x4 diagonalisation), |E|, R_P, Lam_h, K, GW point, B.
Usage: python r_family.py <setting> <point> <sig> [nmax] -> r_family_<setting>_<point>_<sig>.jsonl + printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator, LinearNDInterpolator
from scipy.optimize import brentq, root
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R

SET, PT, SIG = sys.argv[1], sys.argv[2], int(sys.argv[3])
NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 70
fm = float(SET.split('_')[0][:-1]); pat = SET.split('_')[0][-1]
mp = np.load(R.GLHS / 'maps' / f'{SET}_B1.npz', allow_pickle=True)
combos = mp['combos']
k = {'LO': 0, 'Lc': 1, 'HI': 2, 'SC': 0}[PT] if len(combos) == 3 else 0
Lb = float(combos[k][0])
mend = R.MR; g0 = None; yt, yb, ytau = R.YT, R.YB, R.YTAU
if SET.endswith('_sc'):
    for kk in range(3):
        d = json.load(open(R.GLMF / 'glw' / 'glw_thr_out' / f'worker{kk}.json'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) == (fm, pat):
                scd = c['sc']
    mend = scd['mu_m']; g0 = {'4': scd['g4_match'], 'L': scd['gL_match'], 'R': scd['gL_match']}; yt = scd['yt_match']
XD, YD = R.branch(SIG, yb, ytau)
fout = open(HERE / f'r_family_{SET}_{PT}_{SIG:+d}.jsonl', 'w', encoding='utf-8')
print(f'{SET} {PT} sig {SIG:+d}: Lb {Lb:.6e}, mend {mend:.4e}, XD {XD:.6f}, YD {YD:.6f}', flush=True)

# ------------------------------------------------------------------ own interpolant on the admissible exact nodes
yg, sg = mp['yg'], mp['sg']; adm = mp['adm'][:, :, k]
Mu = mp['Mu'][:, :, k, :]; Md = mp['Md'][:, :, k, :]
pts, vals = [], []
for i, y in enumerate(yg):
    for j, s in enumerate(sg):
        if adm[i, j]:
            pts.append((y, math.log(s)))
            vals.append([Mu[i, j, 0], Mu[i, j, 1], Mu[i, j, 2] / (y * s), Md[i, j, 0], Md[i, j, 1], Md[i, j, 2] / (y * s)])
pts = np.array(pts); vals = np.array(vals)
CT = CloughTocher2DInterpolator(pts, vals)
tok = mp['t_ok']
LIN_T = LinearNDInterpolator(np.array([(y, math.log(s)) for y in yg for s in sg]), np.array([tok[i, j] for i in range(len(yg)) for j in range(len(sg))]))


def eig_low(a, b, c):
    """lowest eigenpair of [[a, c], [c, b]] (arrays): w0, w1, (cos, sin) of the lowest eigenvector."""
    tr = 0.5 * (a + b); dd = 0.5 * (a - b); rt = np.sqrt(dd * dd + c * c)
    th = 0.5 * np.arctan2(2 * c, a - b)          # eigenvector of the LARGER eigenvalue at angle th
    return tr - rt, tr + rt, -np.sin(th), np.cos(th)


def cond(blocks, y, s):
    (a, b, c), (e, f, g) = blocks
    with np.errstate(divide='ignore', invalid='ignore'):
        A_, B_ = YD / y, XD / s
        sb2 = A_ * A_ + B_ * B_; ok = sb2 < 1
        sb = np.sqrt(np.where(ok, sb2, 0.25)); cb = np.sqrt(1 - sb * sb)
        cd, sd = A_ / sb, B_ / sb
        wu0, wu1, cu, su = eig_low(a, b, c); wd0, wd1, cd0, sd0 = eig_low(e, f, g)
        RG = cb * np.abs(y * cu + R.KQ * s * su) - yt
        dM = cd * cd * e + sd * sd * f + 2 * cd * sd * g
        lam = (cb * cb * wu0 - sb * sb * dM) / (cb * cb - sb * sb)
        ex = (sb / cb) * (lam * cd - (e * cd + g * sd)); ey = (sb / cb) * (lam * sd - (g * cd + f * sd))
        En = np.hypot(ex, ey)
        S1m = np.minimum(wd0, wu1) - lam
        ang = lambda x, y_: (np.arctan2(y_, x) + np.pi / 2) % np.pi - np.pi / 2
        RP = (ang(cd, sd) - ang(cd0, sd0) + np.pi / 2) % np.pi - np.pi / 2
        uang = ang(cu, su)
    return dict(ok=ok, sb=sb, cb=cb, tb=sb / cb, RG=RG, lam=lam, S1m=S1m, E=En, RP=RP, uang=uang, su2=su * su,
                wu0=wu0, wu1=wu1, wd0=wd0, wd1=wd1)


def interp_blocks(y, s):
    v = CT(np.column_stack([np.ravel(y), np.log(np.ravel(s))]))
    y_ = np.ravel(y); s_ = np.ravel(s)
    return ((v[:, 0], v[:, 1], v[:, 2] * y_ * s_), (v[:, 3], v[:, 4], v[:, 5] * y_ * s_))


# ------------------------------------------------------------------ fine mesh, zero set of R_G
ny, ns = 700, 900
yf = np.linspace(0.05, 1.72, ny); sf = np.geomspace(0.003, 1.36, ns)
YY, SS = np.meshgrid(yf, sf, indexing='ij')
Bl = interp_blocks(YY.ravel(), SS.ravel())
Cm = cond(Bl, YY.ravel(), SS.ravel())
for key in Cm:
    Cm[key] = np.asarray(Cm[key]).reshape(ny, ns) if np.ndim(Cm[key]) else Cm[key]
inside = np.isfinite(Cm['RG']) & Cm['ok'] & (LIN_T(np.column_stack([YY.ravel(), np.log(SS.ravel())])).reshape(ny, ns) > math.log(Lb))
zer, jumps = [], []
for (di, dj) in ((1, 0), (0, 1)):
    a = Cm['RG'][:ny - di, :ns - dj]; b = Cm['RG'][di:, dj:]
    okk = inside[:ny - di, :ns - dj] & inside[di:, dj:]
    du = np.abs((Cm['uang'][di:, dj:] - Cm['uang'][:ny - di, :ns - dj] + np.pi / 2) % np.pi - np.pi / 2)
    for i, j in np.argwhere(okk & (a * b < 0)):
        w = a[i, j] / (a[i, j] - b[i, j])
        y_ = YY[i, j] + w * (YY[i + di, j + dj] - YY[i, j])
        s_ = math.exp(math.log(SS[i, j]) + w * (math.log(SS[i + di, j + dj]) - math.log(SS[i, j])))
        (zer if du[i, j] < 0.1 else jumps).append((y_, s_))
zer = np.array(zer); jumps = np.array(jumps)
Cz = cond(interp_blocks(zer[:, 0], zer[:, 1]), zer[:, 0], zer[:, 1])
print(f'  mesh {ny} x {ns}: {len(zer)} smooth zero-set points, {len(jumps)} jump points; tan b range '
      f'{Cz["tb"].min():.4f}-{Cz["tb"].max():.4f}; interpolant S1 pass (and |E| <= 0.01) at {int(((Cz["S1m"] > 0) & (Cz["E"] <= 0.01)).sum())}',
      flush=True)
fout.write(json.dumps(dict(kind='mesh', n_zero=len(zer), n_jump=len(jumps),
                           zero=[(float(a), float(b), float(t), float(m), float(e), float(p), float(q)) for a, b, t, m, e, p, q in
                                 zip(zer[:, 0], zer[:, 1], Cz['tb'], Cz['S1m'], Cz['E'], Cz['RP'], Cz['su2'])][::3],
                           jumps=[(float(a), float(b)) for a, b in jumps][::3])) + '\n')

# ------------------------------------------------------------------ choose the family points to refine exactly
lt = np.log(Cz['tb'])
sel = set()
bins = np.linspace(lt.min(), lt.max(), NMAX // 2 + 1)
for lo, hi in zip(bins[:-1], bins[1:]):
    idx = np.where((lt >= lo) & (lt <= hi))[0]
    if len(idx):
        # one point per y-cluster in the bin (distinct pieces of the family)
        ys = zer[idx, 0]; order = np.argsort(ys); last = -9
        for q in idx[order]:
            if zer[q, 0] - last > 0.08:
                sel.add(int(q)); last = zer[q, 0]
near = np.where((Cz['S1m'] > -3e-3) & (Cz['E'] < 0.02))[0]
if len(near):
    for q in near[np.linspace(0, len(near) - 1, min(len(near), NMAX // 2)).astype(int)]:
        sel.add(int(q))
# model-P candidates on the family: sign changes of R_P between neighbouring zero-set points (sorted by tan b)
order = np.argsort(lt); candP = []
for q1, q2 in zip(order[:-1], order[1:]):
    if abs(lt[q1] - lt[q2]) < 0.05 and abs(zer[q1, 0] - zer[q2, 0]) < 0.05 and Cz['RP'][q1] * Cz['RP'][q2] < 0 \
       and abs(Cz['RP'][q1]) < 0.6 and abs(Cz['RP'][q2]) < 0.6:
        candP.append((0.5 * (zer[q1, 0] + zer[q2, 0]), math.sqrt(zer[q1, 1] * zer[q2, 1])))
sel = sorted(sel, key=lambda q: lt[q])
print(f'  refining {len(sel)} family points exactly; {len(candP)} model-P candidates on the family', flush=True)

# ------------------------------------------------------------------ exact evaluations
P = R.Ref(fast=True)
c0 = P.c0(1e4, 1.0, 1.0)
cache = {}
def exact(y, s, full=False):
    key = (round(y, 13), round(s, 13))
    if key in cache and not full:
        return cache[key]
    su, adm = P.up(fm, pat, y, s, Lb, g0=g0, mR=mend)
    if not adm:
        cache[key] = None; return None
    sd = P.down(su, c0, Lb, mR=mend, nsave=200)
    cm = sd.sol(math.log(mend))
    Mu_, Md_, _ = P.blocks(cm)
    bl = ((np.array([Mu_[0, 0].real]), np.array([Mu_[1, 1].real]), np.array([Mu_[0, 1].real])),
          (np.array([Md_[0, 0].real]), np.array([Md_[1, 1].real]), np.array([Md_[0, 1].real])))
    c = {kk: (float(v[0]) if np.ndim(v) else v) for kk, v in cond(bl, np.array([y]), np.array([s])).items()}
    out = dict(c=c, Mu=np.real(Mu_), Md=np.real(Md_))
    if full:
        out.update(cm=cm, su=su, sd=sd)
    cache[key] = out
    return out


def curve(tb, u):
    sb = tb / math.sqrt(1 + tb * tb); q = math.sqrt(1 + u * u)
    return YD * q / sb, abs(XD) * q / (sb * u)


def full_eval(y, s, model):
    ev = exact(y, s, full=True)
    c = ev['c']; Mu_, Md_ = ev['Mu'], ev['Md']
    f = R.fit_G(y, s, SIG, yb, ytau)
    w, U = np.linalg.eigh(Mu_); u0 = U[:, 0]
    if y * u0[0] + R.KQ * s * u0[1] < 0:
        u0 = -u0
    LS = R.light_state(Mu_, Md_, u0, f['d'], f['sb'], f['cb'])
    rdir = P.real_dir(LS['h'][:2], LS['h'][2:])
    cm = ev['cm']
    Lam = P.V4(cm, rdir)
    Kp = 0.5 * float(rdir @ P.hess_D5(cm) @ rdir)
    K = LS['lam'] / 2
    gw = P.gw(ev['sd'], ev['su'], mR=mend)
    Bc = gw['B']
    MWR = None
    if gw.get('v'):
        M2 = P.C.mass2(gw['v'] * P.nD5, {0: gw['g']['4'], 1: gw['g']['L'], 2: gw['g']['R']}); MWR = math.sqrt(M2[18, 18])
    two = 4 * (Lam - K * K / (4 * Bc)) if Bc > 0 else None
    return dict(kind='family_point', model=model, y=y, s=s, tanb=f['tb'], S1=LS['S1'], S1_margin_exact=float(min(c['wd0'], c['wu1']) - LS['lam']),
                S1_gap_4x4=LS['S1_gap'], E=LS['Enorm'], RG=c['RG'], RP=c['RP'], sigma_u=float(u0[1] ** 2), d=f['d'], lam_h=LS['lam'],
                M4=LS['eig'], Lam_h=Lam, K=K, K_plane=Kp, B=Bc, conv=gw['conv'], MWR_mR=(MWR / R.MR if MWR else None),
                two_field=two, wu=[c['wu0'], c['wu1']], wd=[c['wd0'], c['wd1']])


t0 = time.time(); nev0 = 0
res = []
for q in sel:
    y0, s0 = zer[q]
    tb = float(Cz['tb'][q]); u0_ = y0 * abs(XD) / (s0 * YD)
    def fRG(lu):
        y_, s_ = curve(tb, math.exp(lu))
        ev = exact(y_, s_)
        if ev is None or not ev['c']['ok']:
            raise ValueError
        return ev['c']['RG']
    root_ = None
    try:
        for dl in (0.01, 0.03, 0.1):
            a, b = math.log(u0_) - dl, math.log(u0_) + dl
            fa, fb = fRG(a), fRG(b)
            if fa * fb < 0:
                root_ = brentq(fRG, a, b, xtol=1e-12, rtol=1e-12, maxiter=100); break
    except ValueError:
        root_ = None
    if root_ is None:
        rec = dict(kind='family_refine_fail', y0=float(y0), s0=float(s0), tanb=tb, S1m_interp=float(Cz['S1m'][q]))
        R.emit(fout, rec); print(f'   tan b {tb:.5f} y {y0:.4f} s {s0:.4f}: no exact sign change near the interpolant root', flush=True)
        continue
    y_, s_ = curve(tb, math.exp(root_))
    rec = full_eval(y_, s_, 'G')
    rec.update(S1m_interp=float(Cz['S1m'][q]), E_interp=float(Cz['E'][q]))
    R.emit(fout, rec); res.append(rec)
    print(f"   tan b {tb:.5f}: y {y_:.5f} s {s_:.5f} R_G {rec['RG']:.1e} | S1 {rec['S1']} margin {rec['S1_margin_exact']:+.2e} "
          f"(interp {rec['S1m_interp']:+.2e}) |E| {rec['E']:.1e} sig_u {rec['sigma_u']:.3f} | Lam_h {rec['Lam_h']:.4f} K {rec['K']:.4f} "
          f"B {rec['B']:.5f} two-field {rec['two_field']:+.4f} M_WR/m_R {rec['MWR_mR'] if rec['MWR_mR'] is None else round(rec['MWR_mR'], 3)} "
          f"({time.time() - t0:.0f} s)", flush=True)

# model P on the family: 2D exact root of (R_G, R_P)
for (y0, s0) in candP:
    def F(x):
        ev = exact(math.exp(x[0]), math.exp(x[1]))
        if ev is None or not ev['c']['ok']:
            return [1.0, 1.0]
        return [ev['c']['RG'], ev['c']['RP']]
    r = root(F, [math.log(y0), math.log(s0)], method='hybr', options=dict(xtol=1e-12))
    if r.success and max(abs(v) for v in F(r.x)) < 1e-8:
        y_, s_ = math.exp(r.x[0]), math.exp(r.x[1])
        rec = full_eval(y_, s_, 'P'); R.emit(fout, rec); res.append(rec)
        print(f"   model P: y {y_:.5f} s {s_:.5f} tan b {rec['tanb']:.5f} | S1 {rec['S1']} margin {rec['S1_margin_exact']:+.2e} |E| {rec['E']:.1e} "
              f"sig_u {rec['sigma_u']:.3f} | two-field {rec['two_field']:+.4f}", flush=True)
    else:
        print(f'   model P candidate at y {y0:.4f} s {s0:.4f}: no exact root ({r.message})', flush=True)

if res:
    tf = [r['two_field'] for r in res if r['two_field'] is not None]
    sc = [r for r in res if r['S1'] and r['E'] <= 0.01]
    print(f'SUMMARY {SET} {PT} sig {SIG:+d}: {len(res)} exact family points, tan b {min(r["tanb"] for r in res):.4f}-'
          f'{max(r["tanb"] for r in res):.4f}; S1 & |E| <= 0.01 at {len(sc)}; two-field part over ALL family points '
          f'{min(tf):+.4f} to {max(tf):+.4f}; over the S1-passing ones '
          f'{(min(r["two_field"] for r in sc) if sc else float("nan")):+.4f} to {(max(r["two_field"] for r in sc) if sc else float("nan")):+.4f}; '
          f'{len(cache)} exact evaluations, {time.time() - t0:.0f} s', flush=True)
fout.close()
