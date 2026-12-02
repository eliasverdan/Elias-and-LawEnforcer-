"""W1 decisive scan (protocol working/W1_PROTOCOL.txt, frozen prefix sha256 0c14bb49...d75a).
Usage: python w1_scan.py <worker> <nworkers> [tier2]
Each worker takes every nworkers-th f-combination; writes w1_scan_out/worker<k>.jsonl (one JSON line per point)."""
import sys, os, json, math, time, hashlib, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'W1_PROTOCOL.txt'
FROZEN = '0c14bb491369996035e2adc192debf132a3f2e1264a4ea92ed2694d210afd75a'
b = PROTO.read_bytes(); mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(b[:b.index(mk) + len(mk)]).hexdigest() == FROZEN, 'protocol prefix changed'
from w1_rg import W1, FastV, sphere_min, orbit_info, is_D5, special_starts
from fastv2 import FastV2, sphere_min_lbfgs
from ps_model import fermion_C2

worker = int(sys.argv[1]); nworkers = int(sys.argv[2]); tier2 = len(sys.argv) > 3 and sys.argv[3] == 'tier2'
yvar = len(sys.argv) > 4 and sys.argv[4] == 'Vy'
PI = math.pi
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.484704 if yvar else 0.458480
LBS = [1.0e16, 3.0e16, 1.0e17, 3.0e17, 1.0e18, 2.435e18]
LNS = [0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
combos = [(fm, p) for fm in FMAX for p in PATS]
smoke = len(sys.argv) > 3 and sys.argv[3] == 'smoke'
verify = '--verify' in sys.argv
if smoke:
    combos = [(0.03, 'H')]; LBS = [2.435e18]; LNS = [0.0, 0.1]
if verify:
    combos = [(1e-5, 'S')]; LBS = [1.0e16]; LNS = [0.0, 0.001, 0.003]
if tier2:
    combos = [(fm, 'H') for fm in (1e-5, 0.3, 0.5681)]
    LBS = [1.0e16, 2.435e18]; LNS = [0.0, 0.01, 0.1, 1.0]
outdir = HERE / ('w1_scan_verify_d3' if verify else 'w1_scan_smoke' if smoke else ('w1_scan_out_tier2' if tier2 else ('w1_scan_out_Vy' if yvar else 'w1_scan_out')))
outdir.mkdir(exist_ok=True)
done_keys = set()
_fp = outdir / f'worker{worker}.jsonl'
if _fp.exists():
    for _l in open(_fp, encoding='utf-8'):
        _r = json.loads(_l); done_keys.add((_r['Lb'], _r['lambdaN'], _r['fmax'], _r['pattern']))
fout = open(_fp, 'a', encoding='utf-8')

w = W1(); C = w.C
sp = special_starts(w)
nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5))             # (37, n, n) Hessians of the basis at D5_R (|phi| = 1)
gD5 = np.array(w.M.B.grad(nD5)); vD5 = w.M.B.val(nD5)
spv = {k: w.M.B.val(v) for k, v in sp.items()}
rng = np.random.default_rng(1000 + worker)
NR, IT = (60, 5000) if tier2 else (16, 2500)
GTOL, FTOL = (1e-10, 1e-14) if '--d3' in sys.argv else (1e-13, 1e-16)
Pmask = np.zeros(C.n, bool); Pmask[C.off['P']:C.off['P'] + 8] = True

def sph_hess_min(c, n=nD5):
    Vpp = np.tensordot(c, H_D5, axes=1); g = c @ gD5
    Pp = np.eye(C.n) - np.outer(n, n)
    Hs = Pp @ (Vpp - (g @ n) * np.eye(C.n)) @ Pp
    ev = np.linalg.eigvalsh(Hs)
    ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
    return float(ev.min()) if len(ev) else 0.0, Vpp

def vacuum(c, restrictP=False):
    fv = FastV2(w, c)
    starts = list(sp.values()) + [rng.normal(size=C.n) for _ in range(NR)]
    S = np.array(starts)
    if restrictP:
        S[:, Pmask] = 0.0
        S = S[np.linalg.norm(S, axis=1) > 1e-8]
    pol = sphere_min_lbfgs(fv, S, keepP=Pmask if restrictP else None, gtol=GTOL, ftol=FTOL)
    best_v, best_x = pol[0]
    info = orbit_info(w, best_x)
    info['n_starts'] = len(S)
    info['second_best'] = float(pol[1][0]) if len(pol) > 1 else None
    return float(best_v), best_x, info

# exactness of the fast evaluator against the basis code (D1)
_c = np.random.default_rng(5).normal(size=w.K); _fv = FastV2(w, _c); _X = np.random.default_rng(6).normal(size=(3, C.n))
_V, _G = _fv.val_grad(_X)
assert np.allclose(_V, [_c @ w.M.B.val(x) for x in _X], rtol=1e-10), 'FastV2 value'
assert np.allclose(_G, [_c @ w.M.B.grad(x) for x in _X], rtol=1e-9, atol=1e-9 * np.abs(_G).max()), 'FastV2 gradient'

def cw_AB(c, g, fam, n=nD5):
    """A, B per unit field along n (MS-bar), scalar masses from V_4''(n), vectors, Weyl fermions."""
    Vpp = np.tensordot(c, H_D5, axes=1)
    ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](n) + cp['y'] * w.M.ys['y'](n)
        mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    mf = np.array(mf)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    K = 1 / (64 * PI * PI)
    neg_scalar = float(ms.min())
    return K * (aS + aV + aF), K * (bS + bV + bF), neg_scalar

def MWR_at(v, g):
    M2 = C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})
    return math.sqrt(M2[18, 18])     # T1 of su(2)_R (index 15 + 3 + 0)

for ci, (fm, pat) in enumerate(combos):
    if ci % nworkers != worker:
        continue
    fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
    t0 = time.time()
    su = w.run_up(MR, G0, fam0, 2.435e18)
    yres = w.maxres
    for Lb in LBS:
        for lN in LNS:
            if (Lb, lN, fm, pat) in done_keys:
                continue
            rec = dict(Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat, tier2=tier2, Vy=yvar, yuk_proj_res=yres, d3=('--d3' in sys.argv))
            c0 = lN * w.cN
            sd = w.run_down(su, c0, Lb, MR)
            cR = sd.y[:, -1]
            # P1 and P2 at m_R
            hmin, _ = sph_hess_min(cR)
            rec['VD5_mR'] = float(cR @ vD5)
            rec['sphHess_min_D5'] = hmin
            rec['special_mR'] = {k: float(cR @ v) for k, v in spv.items()}
            v1, x1, i1 = vacuum(cR)
            rec['P1'] = dict(minV=v1, info=i1, isD5=is_D5(i1))
            if i1['normP'] < 1e-7 * max(i1['normR'], i1['normL']):
                # exact shortcut: the P1 minimiser lies in the P2 subspace, so it is the P2 minimum
                v2, x2, i2 = v1, x1, dict(i1); i2['from_P1'] = True
            else:
                v2, x2, i2 = vacuum(cR, restrictP=True)
            rec['P2'] = dict(minV=v2, info=i2, isD5=is_D5(i2))
            if is_D5(i2):
                # Phi mass block at the P2 vacuum (per unit |phi|^2): rotate the vacuum to D5_R if it is D5_L
                Vpp = np.tensordot(cR, H_D5, axes=1)
                blk = Vpp[np.ix_(Pmask, Pmask)]
                rec['P2']['Phi_block_eigs'] = np.linalg.eigvalsh(blk).tolist()
                rec['P2']['Phi_block'] = blk.tolist()
            # GW: first zero of V_4 along D5 going down from Lambda_b
            ts = sd.t; vals = np.array([sd.y[:, k] @ vD5 for k in range(len(ts))])
            rec['GW'] = None
            neg = np.where(vals <= 0)[0]
            if len(neg):
                k = neg[0]
                if k == 0:
                    tstar = ts[0]
                else:
                    tstar = brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
                cs = sd.sol(tstar)
                g, fam = w.unpack(su.sol(tstar))
                A, B, msmin = cw_AB(cs, g, fam)
                vstar, xstar, istar = vacuum(cs)
                hstar, _ = sph_hess_min(cs)
                gw = dict(mustar=math.exp(tstar), A=A, B=B, minV_sphere=vstar, minimiser=istar, flatD5first=is_D5(istar) or vstar >= -1e-9,
                          sphHess_min_D5=hstar)
                if B > 0:
                    v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
                    gw['v'] = v; gw['MWR'] = MWR_at(v, g)
                rec['GW'] = gw
            rec['sec'] = round(time.time() - t0, 1)
            fout.write(json.dumps(rec) + '\n'); fout.flush()
            t0 = time.time()
print('worker', worker, 'done')
