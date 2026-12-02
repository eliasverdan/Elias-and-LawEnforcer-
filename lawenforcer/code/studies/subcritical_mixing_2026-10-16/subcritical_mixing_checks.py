"""The trace-scalar mixing threshold beta_E* on the subcritical and second-potential branches (16 Oct 2026).

Follow-up of ../mixing_threshold_2026-10-16/ (its NOTE.md next step 2 and section 7) on the branches of
../einstein_block_diagonal_2026-10-15/ (EB.BRANCH_SPECS): the subcritical branches m2 = -10, g4 = -3, -1, -1/2 and the
second potential m2 = -15, g4 = 2. Einstein-frame metrics
    G = G_lam(h, h) + 2 beta_E p tr h + C p^2        (omega = 1, K0 = 1),   s = -(1 + n lam)/n,
on the static l = 0 sector of LMS's cavity. beta* = the smallest beta_E > 0 with an LMS excess on a given saddle; the
saddles have phibar > 0, and beta_E < 0 on a saddle is beta_E > 0 on its mirror -phibar (check A4).
Sections:
  A exact structure: the two-level corner pencil with beta_E = b s; the Jordan unfolding of the bifurcation end; the
    N-orthogonal split of the corner norm and the definite-block lemma; T = P = X and the mirror symmetry
  B the engine's threshold on 25 saddles x 3 metrics, both signs of beta_E, and what the excess is made of
  C the bifurcation end: K(lam) of the m2 = -15 potential, small-amplitude thresholds on six potentials, and why the
    unstable subcritical branches have none
  D the models M2 (MT.m2) and M1 (the pure-trace pencil) against the engine
  E the corner with beta_E != 0: the corner pencil (A, M x [[-1, b], [b, rho]]), the corner theorem with beta_E = b s,
    the definite-block bound, s << beta_E, and the lens at fixed beta_E
Run
    python subcritical_mixing_checks.py              (all sections)
    python subcritical_mixing_checks.py A E          (selected sections; D uses B, which then runs too)
(For development, SUBMIX_CACHE=<file> stores the built saddles and (t, p) data there and reuses them on the next run.)
It imports ../matter_window_hairy_2026-10-15/matter_window_hairy_checks.py (HW: engine, saddles, reduced action),
../einstein_block_diagonal_2026-10-15/einstein_block_diagonal_checks.py (EB: BRANCH_SPECS, job_branch, tp_data) and
../mixing_threshold_2026-10-16/mixing_threshold_checks.py (MT: forms_b, tp_blocks_b, Ntp, pencil, m2, inertia,
zero_mode_norm, full_excess, edge) and runs on all cores but one.
Every check prints PASS or FAIL and a method tag: [symbolic], [numerical], [numerical, sampled].
Conventions (those of the hairy note): n = 4, F0 = 2, Z = 1, Lam = -3, r0 = 3 sqrt(3/11), alpha_LMS = 2 lam.
"""
import math
import os
import pickle
import sys
import time
from multiprocessing import Pool

import numpy as np
import scipy.linalg as sla
import scipy.optimize as so
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
for _d in ('matter_window_hairy_2026-10-15', 'einstein_block_diagonal_2026-10-15', 'mixing_threshold_2026-10-16'):
    sys.path.insert(0, os.path.join(HERE, '..', _d))
import matter_window_hairy_checks as HW                       # noqa: E402
import einstein_block_diagonal_checks as EB                   # noqa: E402
import mixing_threshold_checks as MT                          # noqa: E402

n = HW.n
RESULTS = []
SECTION_COUNTS = {}
_CURRENT = ["-"]


def report(name, ok, detail=""):
    RESULTS.append(bool(ok))
    SECTION_COUNTS.setdefault(_CURRENT[0], [0, 0])
    SECTION_COUNTS[_CURRENT[0]][0 if ok else 1] += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""), flush=True)


def section(tag, title):
    _CURRENT[0] = tag
    print("\n" + "=" * 110 + f"\n{tag}. {title}\n" + "=" * 110, flush=True)


def note(text):
    print("       " + text, flush=True)


# =============================================================================================== metrics and saddles
LC = [(-0.5, 1.0), (-0.75, 1.0), (-0.3, 1.0)]
PICKS = [('sub', i) for i in (0, 2, 4, 7, 8, 9, 13, 16, 20)] + [('g4m1', i) for i in range(4)] + \
        [('g4m05', i) for i in range(3)] + [('second', i) for i in range(9)]
BRANCH = {'sub': (-10.0, -3.0), 'g4m1': (-10.0, -1.0), 'g4m05': (-10.0, -0.5), 'second': (-15.0, 2.0)}
SMALL = {'s_g4m3': (-10.0, -3.0), 's_g4m2': (-10.0, -2.0), 's_g4m1': (-10.0, -1.0), 's_g4m05': (-10.0, -0.5),
         's_g4m025': (-10.0, -0.25), 's_m15': (-15.0, 2.0)}
SMALL_PH = (0.02, 0.05, 0.1)
CORNER = [('sub', 2), ('sub', 8), ('sub', 13), ('sub', 20), ('g4m1', 0), ('g4m1', 2), ('g4m05', 1), ('superc', 0),
          ('superc', 1), ('second', 0), ('second', 3)]
LAMS_K = MT.LAMS_K
K10_MT = {-0.26: 0.5232, -0.3: 0.5475, -0.4: 0.6194, -0.5: 0.7132, -0.6: 0.8404, -0.75: 1.1485, -0.9: 1.8226}
SAD = {}
edge = MT.edge
fmt = MT.fmt


def job_build(kind):
    t0 = time.time()
    if kind in BRANCH:
        _, rb, pts, _ = EB.job_branch(kind)
        out = dict(rb=rb, pts=pts)
    elif kind == 'superc':                                         # two supercritical controls (g4 = 1)
        br = HW.Branch(HW.Pot(-10.0, 1.0))
        pts = [br.at_phih(ph) for ph in (0.5, 1.0)]
        out = dict(rb=br.rb, pts=pts)
    else:
        br = HW.Branch(HW.Pot(*SMALL[kind]))
        pts = [br.at_phih(ph, step=0.01) for ph in SMALL_PH]
        tr = br.trivial_b
        tr.red, tr.kind, tr.idx = HW.reduced_info(tr)[0], kind, -1
        out = dict(rb=br.rb, pts=pts, triv=tr)
    for i, sd in enumerate(out['pts']):
        sd.red = HW.reduced_info(sd)[0]
        sd.kind, sd.idx = kind, i
    out['t'] = time.time() - t0
    return kind, out


def _init_worker(blob):
    SAD.update(pickle.loads(blob))
    HW.engine('E')


def sdk(key):
    kind, i = key
    return SAD[kind][i] if i >= 0 else SAD[kind + '_triv']


def lab(key):
    sd = sdk(key)
    return f"{key[0]}[{key[1]}] phih={sd.phih:.3f}"


# =============================================================================================== pencils and helpers

def cexcess(B, rho, b):
    """excess (count #(Re mu < 0) minus mode index) of the corner pencil (A, [[-T, b X], [b X^T, rho P]])"""
    N = B['N']
    Nm = np.zeros((2 * N, 2 * N))
    Nm[:N, :N] = -B['T']
    Nm[N:, N:] = rho * B['P']
    Nm[:N, N:] = b * B['X']
    Nm[N:, :N] = b * B['X'].T
    w = sla.eig(B['A'], Nm, right=False)
    w = w[np.isfinite(w)]
    return int(np.sum(w.real < 0)) - (MT.inertia(B['A'])[0] - MT.inertia(Nm)[0])


def bcorner_excess(B, kappa, sg):
    """the s << beta_E limit: (A, [[0, sg X], [sg X^T, kappa P]])"""
    N = B['N']
    Nm = np.zeros((2 * N, 2 * N))
    Nm[N:, N:] = kappa * B['P']
    Nm[:N, N:] = sg * B['X']
    Nm[N:, :N] = sg * B['X'].T
    w = sla.eig(B['A'], Nm, right=False)
    w = w[np.isfinite(w)]
    return int(np.sum(w.real < 0)) - (MT.inertia(B['A'])[0] - MT.inertia(Nm)[0])


def rho_star_b(B, b, lo=1e-7, hi=1e4, it=48):
    """the outer edge of the corner lens at fixed b, sup {rho: excess > 0} (the failing rho form an initial segment;
    at large b the excess at small rho is 4, 6, ..., so the edge of the last pair is wanted)"""
    elo, ehi = cexcess(B, lo, b), cexcess(B, hi, b)
    if elo <= 0 or ehi > 0:
        return None, elo, ehi
    for _ in range(it):
        mid = math.sqrt(lo * hi)
        if cexcess(B, mid, b) > 0:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi), elo, ehi


def hpp_min(B, b):
    """lowest eigenvalue of (H++(b), P), H++(b) = A_pp + 2 b A_tp + b^2 A_tt: the Hessian on V+ = {(b p, p)}"""
    N = B['N']
    A = B['A']
    it, ip = np.arange(N), np.arange(N, 2 * N)
    H = A[np.ix_(ip, ip)] + b * (A[np.ix_(it, ip)] + A[np.ix_(ip, it)]) + b * b * A[np.ix_(it, it)]
    return float(sla.eigh((H + H.T) / 2, B['P'], eigvals_only=True)[0])


def scan_thr(f, grid, tol=2e-4, ex=None):
    """first grid point with f > 0, refined by bisection; then the first later grid point with f = 0 (the end of an
    island), refined; the grid may run to negative values"""
    ex = [f(b) for b in grid] if ex is None else ex
    k = next((i for i, e in enumerate(ex) if e > 0), None)
    if k is None:
        return None, None, ex
    if k == 0:
        bs = float(grid[0])
    else:
        lo, hi = grid[k - 1], grid[k]
        while abs(hi - lo) > tol:
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        bs = 0.5 * (lo + hi)
    j = next((i for i in range(k + 1, len(ex)) if ex[i] <= 0), None)
    close = None
    if j is not None:
        lo, hi = grid[j - 1], grid[j]
        while abs(hi - lo) > tol:
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        close = 0.5 * (lo + hi)
    return bs, close, ex


def axis_mode(R):
    """among the modes with Re mu < 0, the one closest to the imaginary axis (the one that has just crossed)"""
    neg = [m for m in R['phys'] if m['mu'].real < 0]
    if not neg:
        return None
    m = max(neg, key=lambda m: (m['mu'].real, m['mu'].imag))
    return complex(m['mu']), m['ns']


def reduced_blocks(sd):
    """the reduced canonical action's Hessian in (r+, phi at the nodes): H_rr, the lowest scalar level at fixed r+
    (HW.dressed_levels) and the lowest level of the scalar block with r+ eliminated, H_pp - H_pr H_rr^-1 H_rp"""
    I, g, H = HW.Reduced(sd.slv.N, sd.pot).hessian(sd.rp, sd.u[:sd.slv.N + 1], sd.bw)
    H = (H + H.T) / 2
    S, V = sd.nodal['sig'][0], sd.nodal['V'][0]
    Mw = (HW.cheb_ops(sd.slv.N)[3] * (sd.r0 - sd.rp) * S * sd.rn ** 2)[1:]
    Pn = 4 * math.pi * sd.bw / math.sqrt(V[0])
    Hrr, Hpr, Hpp = H[0, 0], H[1:, 0], H[1:, 1:]
    Sf = Hpp - np.outer(Hpr, Hpr) / Hrr
    fixed = sla.eigh(Hpp / Pn, np.diag(Mw), eigvals_only=True)
    full = sla.eigh(Sf / Pn, np.diag(Mw), eigvals_only=True)
    return dict(Hrr=float(Hrr), fixed=float(fixed[0]), full=float(full[0]), nred=int(np.sum(np.linalg.eigvalsh(H) < 0)),
                nfull=int(np.sum(full < 0)))


# =============================================================================================== pool jobs

def job_tp(key):
    sd = sdk(key)
    d = EB.tp_data(sd, 40, want_rho=True)
    B = MT.tp_blocks_b(sd, 40)
    sc = float(np.max(np.abs(B['T'])))
    tpx = max(float(np.max(np.abs(B['T'] - B['P']))), float(np.max(np.abs(B['T'] - B['X'])))) / sc
    out = dict(theta1=d['theta1'], sigma1=d['sigma1'], nu1=d['nu1'], rho=d['rho_star'], nHpp=d['nHpp'], nSp=d['nSp'],
               tpx=tpx, red=sd.red, phih=float(sd.phih), rp=float(sd.rp))
    out.update(reduced_blocks(sd))
    return key, out


def job_mirror(args):
    """the engine on the mirror saddle -phibar at -beta_E against the saddle at +beta_E, and at -beta_E"""
    key, lam, b, C = args
    sd = sdk(key)
    N1 = sd.slv.N + 1
    u = sd.u.copy()
    u[:N1] *= -1
    sm = HW.Saddle(sd.slv, u, sd.rp, sd.pot)
    redm = HW.reduced_info(sm)[0]
    R1, R2, R3 = HW.run(sd, lam, b, C), HW.run(sm, lam, -b, C), HW.run(sd, lam, -b, C)
    a1 = np.array(sorted([m['mu'] for m in R1['phys']], key=abs))[:30]
    a2 = np.array([m['mu'] for m in R2['phys']])
    dev = max(float(np.min(np.abs(a2 - z))) / max(1.0, abs(z)) for z in a1)
    return args, dict(dev=dev, n=(R1['n_lms'], R2['n_lms'], R3['n_lms']), red=(sd.red, redm), phm=float(sm.phih))


def job_thr(args):
    """the engine's first onset on the scan sg * [0, 0.98 x the W2 edge] (41 points, bisected to 2e-4), N = 56 brackets,
    what the excess is made of just above, and the end of an island if the excess closes again"""
    key, lam, C, sg = args
    sd = sdk(key)
    e = edge(lam, C)
    grid = sg * np.linspace(0, 0.98 * e, 41)
    f = lambda b: MT.full_excess(sd, lam, b, C, 40)[0]
    bs, close, ex = scan_thr(f, grid)
    out = dict(bs=bs, close=close, ex=ex, neg=min(ex))
    d = 0.002 * sg
    if bs is None:
        out['e56_end'] = MT.full_excess(sd, lam, float(grid[-1]), C, 56)[0]
        return args, out
    out['b56'] = (MT.full_excess(sd, lam, bs - d, C, 56)[0], MT.full_excess(sd, lam, bs + d, C, 56)[0])
    e1, R = MT.full_excess(sd, lam, bs + d, C, 40)
    out['above'] = (e1, R['n_negnorm'], R['n_cplx'], R['nW'], R['delta'])
    out['cross'] = axis_mode(R)
    e0, R0 = MT.full_excess(sd, lam, bs - d, C, 40)
    out['below'] = (e0, R0['n_negnorm'], R0['n_cplx'], R0['nW'], R0['delta'])
    can = sorted([complex(m['mu']) for m in R0['phys'] if m['mu'].real < 0 and m['ns'] > 0 and abs(m['mu'].imag) < 1e-8],
                 key=lambda z: z.real)
    out['canon'] = can
    if close is not None:
        out['c56'] = (MT.full_excess(sd, lam, close - d, C, 56)[0], MT.full_excess(sd, lam, close + d, C, 56)[0])
        out['cross_close'] = axis_mode(MT.full_excess(sd, lam, close - d, C, 40)[1])
    return args, out


def job_m2thr(args):
    """M2's first onset (its excess relative to its own mode index), N = 56 brackets; M1's first onset"""
    key, lam, C = args
    sd = sdk(key)
    e = edge(lam, C)
    grid = np.linspace(0, 0.98 * e, 41)
    rows = [MT.m2(sd, lam, float(b), C, 40) for b in grid]
    f = lambda b: MT.m2(sd, lam, b, C, 40)['excess']
    bs, close, ex = scan_thr(f, grid, ex=[r['excess'] for r in rows])
    out = dict(bs=bs, close=close, ex=ex, idx=sorted(set(r['index'] for r in rows)), nN=sorted(set(r['nN'] for r in rows)),
               dim=rows[0]['dim'], index0=rows[0]['index'], nN0=rows[0]['nN'])
    if bs is not None:
        out['b56'] = (MT.m2(sd, lam, bs - 2e-3, C, 56)['excess'], MT.m2(sd, lam, bs + 2e-3, C, 56)['excess'])
    B = MT.tp_blocks_b(sd, 40)
    s = -0.25 - lam
    g1 = np.linspace(0, 0.98 * e, 401)
    f1 = lambda b: MT.pencil(B['A'], MT.Ntp(B, s, b, C))['excess']
    out['m1'] = scan_thr(f1, g1, tol=1e-6)[0]
    return args, out


def job_K(args):
    """K(lam) of the hair zero mode on Schwarzschild-AdS at the potential's own r_b (as MT.job_zero)"""
    kind, lam, C = args
    sd = SAD[kind + '_triv']
    r = [MT.zero_mode_norm(sd, lam, b, C) for b in (0.0, 0.5, 1.0)]
    q = [x['nz'] / x['Pu'] for x in r]
    K1, K2 = (q[0] - q[1]) / 0.25, (q[0] - q[2]) / 1.0
    root = so.brentq(lambda b: MT.zero_mode_norm(sd, lam, b, C)['nz'], 0.5 * math.sqrt(C / K2), 1.5 * math.sqrt(C / K2),
                     xtol=1e-10)
    z56 = MT.zero_mode_norm(sd, lam, root, C, N=56)
    return args, dict(q0=q[0], K1=K1, K2=K2, root=root, n56=z56['nz'] / z56['Pu'], hz=max(x['hz'] for x in r),
                      gap=min(x['gap'] for x in r))


def job_near0(args):
    """the three eigenvalues of smallest |mu| at beta_E = f beta0 (with their norm signs)"""
    key, lam, C, b = args
    e, R = MT.full_excess(sdk(key), lam, b, C, 40)
    low = sorted(R['phys'], key=lambda m: abs(m['mu']))[:3]
    return args, dict(ex=e, nn=R['n_negnorm'], nc=R['n_cplx'], low=[(complex(m['mu']), m['ns']) for m in low])


def job_corner(key):
    """the corner pencil with beta_E = b s: rho*(b), the birth point b_z of the lens at rho -> 0+, the definite-block
    interval {b: H++(b) > 0}, the s << beta_E limit, and N = 56 checks"""
    sd = sdk(key)
    B, B56 = MT.tp_blocks_b(sd, 40), MT.tp_blocks_b(sd, 56)
    BS = [-2.0, -1.0, -0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    rs = {b: rho_star_b(B, b) for b in BS}
    rho0 = 1e-7
    f0 = lambda b: cexcess(B, rho0, b)
    bgrid = np.concatenate([-np.geomspace(4.0, 1e-3, 25), [0.0], np.geomspace(1e-3, 64.0, 40)])
    e0 = [f0(float(b)) for b in bgrid]
    k = next((i for i in range(1, len(bgrid)) if e0[i] > 0), None)
    bz = None
    if k is not None and e0[0] == 0:
        lo, hi = float(bgrid[k - 1]), float(bgrid[k])
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if f0(mid) > 0:
                hi = mid
            else:
                lo = mid
        bz = 0.5 * (lo + hi)
    mono = all(x <= y for x, y in zip(e0, e0[1:]))
    # the definite-block interval: hpp_min is concave in b (A_tt < 0), so {hpp_min > 0} is an interval
    res = so.minimize_scalar(lambda b: -hpp_min(B, b), bounds=(-4.0, 4.0), method='bounded', options=dict(xatol=1e-10))
    bmax, hmax = float(res.x), -float(res.fun)
    lem = None
    if hmax > 0:
        bl = so.brentq(lambda b: hpp_min(B, b), bmax - 8.0, bmax, xtol=1e-12) if hpp_min(B, bmax - 8.0) < 0 else None
        bu = so.brentq(lambda b: hpp_min(B, b), bmax, bmax + 8.0, xtol=1e-12)
        lem = (bl, bu)
    # s << beta_E: the counts of the corner pencil at rho = kappa b, b -> infinity, and the limit pencil
    KAP = [0.01, 0.05, 0.2, 1.0, 3.0]
    large = {b: [cexcess(B, kap * b, b) for kap in KAP] for b in (10.0, 100.0, 1e4)}
    lim = [bcorner_excess(B, kap, +1) for kap in KAP]
    limneg = [bcorner_excess(B, kap, -1) for kap in KAP] + [cexcess(B, kap * abs(b), b) for kap in KAP for b in (-10.0, -1e4)]
    kgrid = np.geomspace(1e-3, 30.0, 60)
    kx = [bcorner_excess(B, float(kap), +1) for kap in kgrid]
    i = next((i for i in range(len(kgrid) - 1) if kx[i] > 0 and all(x == 0 for x in kx[i + 1:])), None)
    kstar = None
    if i is not None:                                              # the edge of the last pair, bisected in log kappa
        lo, hi = float(kgrid[i]), float(kgrid[i + 1])
        for _ in range(30):
            mid = math.sqrt(lo * hi)
            if bcorner_excess(B, mid, +1) > 0:
                lo = mid
            else:
                hi = mid
        kstar = math.sqrt(lo * hi)
    conv = {(kap, b): (cexcess(B, kap * b, b), cexcess(B56, kap * b, b)) for (kap, b) in
            [(0.05, 100.0), (0.2, 100.0), (0.01, 1e4), (0.5, 16.0)]}
    rs56 = {b: rho_star_b(B56, b)[0] for b in (-0.25, 0.5, 2.0)}
    # the excess inside the lens at rho = rho*(b)/2
    inside = {b: cexcess(B, rs[b][0] / 2, b) for b in BS if rs[b][0] is not None}
    return key, dict(rs=rs, bz=bz, e0=e0, bgrid=list(bgrid), mono=mono, lem=lem, hmax=hmax, bmax=bmax,
                     hpp0=hpp_min(B, 0.0), large=large, lim=lim, limneg=limneg, kstar=kstar, conv=conv, rs56=rs56,
                     inside=inside)


def job_cstar_b(args):
    """the engine's lens boundary C*(s)/s at fixed s with beta_E = b s (bisection in log C)"""
    key, s, b = args
    sd = sdk(key)
    lam = -0.25 - s
    f = lambda C: MT.full_excess(sd, lam, b * s, C, 40)[0]
    lo, hi = 1e-4 * s, 1e3 * s
    elo, ehi = f(lo), f(hi)
    if elo == ehi:
        return args, (None, elo, ehi)
    for _ in range(36):
        mid = math.sqrt(lo * hi)
        if f(mid) == elo:
            lo = mid
        else:
            hi = mid
    return args, (math.sqrt(lo * hi) / s, elo, ehi)


def _B(key):
    cache = SAD.setdefault('_B', {})
    if key not in cache:
        cache[key] = MT.tp_blocks_b(sdk(key), 40)
    return cache[key]


def job_fix(args):
    """the engine at fixed beta_E with s << |beta_E|, C = kappa |beta_E|, against the corner pencil at (C/s, beta_E/s)"""
    key, s, beta, kap = args
    C = kap * abs(beta)
    e, R = MT.full_excess(sdk(key), -0.25 - s, beta, C, 40)
    return args, (e, R['n_negnorm'], R['n_cplx'], R['nW'], cexcess(_B(key), C / s, beta / s))


def job_strip(args):
    """the engine at (s, beta_E, C) (None outside the W2 window), the corner pencil at (C/s, beta_E/s), and the frequency
    of the unstable mode nearest the imaginary axis"""
    key, s, beta, C = args
    if beta ** 2 >= 4 * s + (0.75 - s) * C:
        return args, None
    e, R = MT.full_excess(sdk(key), -0.25 - s, beta, C, 40)
    am = axis_mode(R) if e > 0 else None
    return args, (e, cexcess(_B(key), C / s, beta / s), None if am is None else abs(am[0].imag))


def job_grid(args):
    """the lens at fixed beta_E: engine excess on an (s, C) grid (None outside the W2 window), the corner pencil's at
    (C/s, beta_E/s), and the corner pencil's at C/1.15 and 1.15 C (to mark cells next to one of its boundaries)"""
    key, s, beta, C = args
    if beta ** 2 >= 4 * s + (0.75 - s) * C:                       # W2 < 0 iff beta^2 < 4 s + (1 + lam) C
        return args, (None, None, None)
    B = _B(key)
    return args, (MT.full_excess(sdk(key), -0.25 - s, beta, C, 40)[0], cexcess(B, C / s, beta / s),
                  (cexcess(B, C / (1.15 * s), beta / s), cexcess(B, 1.15 * C / s, beta / s)))


# =============================================================================================== A: exact structure

def run_A():
    section("A", "Exact structure: the corner pencil with beta_E = b s, the Jordan unfolding, the N-orthogonal split")
    # A1 the two-level corner pencil
    m, a, nu, rho, b, mu = sp.symbols('m a nu rho b mu', real=True)
    H = sp.Matrix([[-m, a], [a, nu]])
    Nm = sp.Matrix([[-1, b], [b, rho]])
    c2, c1, c0 = sp.Poly(sp.expand((H - mu * Nm).det()), mu).all_coeffs()
    prod, summ = sp.simplify(c0 / c2), sp.simplify(-c1 / c2)
    ok = sp.simplify(prod - (m * nu + a ** 2) / (rho + b ** 2)) == 0 and \
        sp.simplify(summ - (m * rho + nu + 2 * a * b) / (rho + b ** 2)) == 0
    th = m + a ** 2 / nu                                           # -S_t of the two-level system
    ok &= sp.simplify(sp.expand(th * nu) - (m * nu + a ** 2)) == 0
    rs = sp.solve(sp.Eq(m * rho + nu + 2 * a * b, 0), rho)[0]
    ok &= sp.simplify(rs - (-(nu + 2 * a * b) / m)) == 0
    bz = sp.solve(sp.Eq(nu + 2 * a * b, 0), b)[0]
    Hpp = nu + 2 * a * b - m * b ** 2                              # the Hessian on V+ = {(b p, p)}
    ok &= sp.simplify(Hpp.subs(b, bz) + m * bz ** 2) == 0
    report("A1 the two-level corner pencil H = [[-m, a], [a, nu]] (m > 0: the conformal level; nu: the scalar level; a: "
           "the hair coupling), N = [[-1, b], [b, rho]] (rho = C/s, b = beta_E/s): product of the roots (m nu + a^2)/(rho + "
           "b^2), sum (m rho + nu + 2 a b)/(rho + b^2). (i) For nu < 0 the product is positive iff theta = m + a^2/nu < 0 "
           "(EB's lens criterion); then the excess is 2 iff rho < rho*(b) = -(nu + 2 a b)/m: the corner line moves "
           "linearly in b, out for a b < 0 and in for a b > 0, and the lens closes at b_z = -nu/(2a). (ii) For theta > 0 the "
           "product is negative: one root of Re < 0 for every (rho, b), no excess. (iii) For nu > 0 (A_pp > 0) the "
           "product is positive and the excess is 2 iff rho < -(nu + 2ab)/m, i.e. for b beyond b_z = -nu/(2a): with "
           "beta_E != 0 the corner fails on A_pp > 0 saddles too. (iv) H++(b) = nu + 2ab - m b^2 equals -m b_z^2 < 0 at "
           "b_z, so the definite-block interval {H++ > 0} lies strictly inside {no lens} [symbolic]", ok,
           f"product = {sp.factor(prod)}, sum = {sp.factor(summ)}")
    # A2 the Jordan unfolding at the bifurcation end
    nu_, a_, h_, n_, c_, mm_, mu_ = sp.symbols('nu a h n c mm mu', real=True)
    H2 = sp.Matrix([[nu_, a_], [a_, h_]])
    N2 = sp.Matrix([[n_, c_], [c_, mm_]])
    d2, d1, d0 = sp.Poly(sp.expand((H2 - mu_ * N2).det()), mu_).all_coeffs()
    prod2, sum2 = sp.simplify(d0 / d2), sp.simplify(-d1 / d2)
    sig = nu_ - a_ ** 2 / h_                                       # the Schur complement of H on the hair mode
    ok = sp.simplify(prod2.subs(n_, 0) - (-h_ * sig / c_ ** 2)) == 0
    ok &= sp.simplify(sum2.subs({nu_: 0, a_: 0}) - n_ * h_ / (n_ * mm_ - c_ ** 2)) == 0
    # at the bifurcation (nu = a = 0): mu = 0 (the zero mode, norm n) and the partner mu2 = n h/(n mm - c^2)
    mu2 = n_ * h_ / (n_ * mm_ - c_ ** 2)
    v = sp.Matrix([-c_ / n_, 1])                                   # row 1 of (H2 - mu2 N2) v = 0 at nu = a = 0
    res = sp.simplify(((H2 - mu2 * N2).subs({nu_: 0, a_: 0}) * v))
    nv = sp.simplify((v.T * N2 * v)[0])
    ok &= all(sp.simplify(x) == 0 for x in res) and sp.simplify(nv - (mm_ - c_ ** 2 / n_)) == 0
    report("A2 the bifurcation end as a Jordan unfolding (the hair zero mode u with slice norm n = C int u^2 - beta_E^2 K "
           "and its Jordan partner w, H w = N u at beta0, h = w^T H w = w^T N u, c = the norm coupling): in the 2 x 2 "
           "Schur-reduced pencil (H, N) = ([[nu, a], [a, h]], [[n, c], [c, mm]]) the product of the two near-zero roots is "
           "-h sigma_eff/c^2 at n = 0, sigma_eff = nu - a^2/h the hair level with everything else integrated out, and at "
           "the bifurcation (nu = a = 0) the partner root is n h/(n mm - c^2) with norm mm - c^2/n. The rule reads the "
           "transition forwards for beta < beta0 (MT) only if h < 0 (else the partner is a negative mode of negative "
           "norm for 0 < n << 1). Then the sum has the sign of n, and: for beta > beta0 (n < 0) both roots have Re < 0 "
           "iff sigma_eff > 0. So the bifurcation end beta* -> beta0 exists iff sigma_eff > 0; if sigma_eff < 0 one root "
           "is negative on both sides of beta0 and the count does not change. By Haynsworth sigma_eff < 0 iff the hairy "
           "saddle's canonical count exceeds the trivial saddle's (0 here) [symbolic]", ok,
           f"product = {sp.factor(prod2)}; partner norm = {sp.factor(nv)}")
    # A3 the N-orthogonal split of the corner norm and the definite-block lemma
    t1, p1, T_, b_, r_ = sp.symbols('t1 p1 T b rho', real=True)
    Att, Atp, App = sp.symbols('A_tt A_tp A_pp', real=True)
    t = t1 + b_ * p1
    Nq = sp.expand(-T_ * t ** 2 + 2 * b_ * T_ * t * p1 + r_ * T_ * p1 ** 2)
    ok = sp.simplify(Nq - (-T_ * t1 ** 2 + (r_ + b_ ** 2) * T_ * p1 ** 2)) == 0
    Hq = lambda tt, pp: Att * tt ** 2 + 2 * Atp * tt * pp + App * pp ** 2
    Sp_ = App - Atp ** 2 / Att
    ok &= sp.simplify(Hq(b_ * p1, p1) - Sp_ * p1 ** 2 - Att * (b_ + Atp / Att) ** 2 * p1 ** 2) == 0
    report("A3 with T = P = X (A4) the corner norm is M x [[-1, b], [b, rho]] and the split V- = {(t, 0)}, V+ = {(b p, p)} "
           "is N-orthogonal for every rho: N = -M t'^2 + (rho + b^2) M p^2 with t' = t - b p. On V- the Hessian is A_tt < 0, "
           "on V+ it is H++(b) = A_pp + 2 b A_tp + b^2 A_tt. By EB's definite-block lemma (its A4), H++(b) > 0 implies "
           "Re mu > 0 for every eigenvalue, for every rho > 0: the corner is provably safe on that b-interval. Since "
           "H++(b) = S_p + A_tt (b + A_tt^-1 A_tp)^2 <= S_p (pointwise in the two-level form, as forms in general by "
           "concavity in t), the bound exists only where sigma1 > 0 [symbolic]", ok)


def run_A4(P, S, TP):
    keys = list(TP)
    tpx = max(TP[k]['tpx'] for k in keys)
    pts = [(('sub', 13), -0.5, 1.1, 1.0), (('superc', 0), -0.5, 0.9, 1.0), (('second', 3), -0.75, 0.7, 1.0)]
    MR = dict(P.map(job_mirror, pts))
    ok = tpx < 1e-12 and all(MR[k]['dev'] < 1e-8 and MR[k]['n'][0] == MR[k]['n'][1] and MR[k]['red'][0] == MR[k]['red'][1]
                             and MR[k]['phm'] < 0 for k in pts) and all(MR[k]['n'][0] != MR[k]['n'][2] for k in pts)
    report("A4 (i) for omega = 1 the trace mass, the scalar mass and the cross mass are the same matrix, T = P = X = M (the "
           "nodal mass matrix, sigma r^2 dr), on all saddles, so N_tp = M x [[-s, beta_E], [beta_E, C]] and M1 is the "
           "corner pencil at (rho, b) = (C/s, beta_E/s). (ii) The mirror symmetry phi -> -phi: the engine on the mirror "
           "saddle -phibar at -beta_E reproduces the saddle at +beta_E (lowest 30 eigenvalues, LMS count, canonical "
           "count), while +beta_E and -beta_E differ on the same saddle: a metric with beta_E != 0 must pass both signs "
           "on one saddle [numerical]", ok,
           f"max |T - P|, |T - X| / |T| = {tpx:.1e} over {len(keys)} saddles; mirror: " + "; ".join(
               f"{lab(k[0])} lam={k[1]} beta={k[2]}: deviation {MR[k]['dev']:.1e}, counts (+b, mirror -b, -b) = "
               f"{MR[k]['n']}" for k in pts))


# =============================================================================================== B: engine thresholds

def run_B(P, S, TP):
    section("B", "The engine's threshold beta*(saddle) on the subcritical and second-potential branches")
    t0 = time.time()
    jobs = [(key, lam, C, sg) for (lam, C) in LC for key in PICKS for sg in (+1, -1)]
    FU = dict(P.map(job_thr, jobs, chunksize=1))
    okb, okc, okz, rows = True, True, True, []
    for (lam, C) in LC:
        e = edge(lam, C)
        r_ = []
        for key in PICKS:
            r = FU[(key, lam, C, +1)]
            okz &= r['neg'] >= 0 and r['ex'][0] == 0
            if r['bs'] is not None:
                okb &= r['b56'][0] == 0 and r['b56'][1] > 0
                okb &= all(x == 0 for x, bb in zip(r['ex'], np.linspace(0, 0.98 * e, 41)) if bb < r['bs'])
                ab = r['above']
                okc &= ab[3] == 0 and ab[4] == TP[key]['red'] and ab[0] == 2 * ab[1] + ab[2] and ab[0] > 0
                if r['close'] is not None:
                    okb &= r['c56'][0] > 0 and r['c56'][1] == 0
            else:
                okb &= r['e56_end'] == 0
            cr = r.get('cross')
            r_.append('-' if r['bs'] is None else f"{r['bs']:.4f}" + ('' if r['close'] is None else f"..{r['close']:.4f}")
                      + (f" ({abs(cr[0].imag):.2f})" if cr is not None else ''))
        rows.append(f"lam={lam} C={C} (W2 edge {e:.4f}): " + ", ".join(f"{lab(k)}: {x}" for k, x in zip(PICKS, r_)))
    report("B1 the engine's threshold beta* (beta_E > 0), bisected to 2e-4 after a 41-point scan to 0.98 x the W2 edge, on "
           "25 saddles (g4 = -3: 9, g4 = -1: 4, g4 = -1/2: 3, second potential: 9) x 3 metrics: no excess at beta_E = 0 (C = 1 "
           "lies outside every beta_E = 0 lens) and none below beta* on the scan; N = 56 confirms every bracket (excess 0 "
           "at beta* - 0.002, > 0 at beta* + 0.002) and every island end; where there is no threshold, N = 56 agrees at "
           "0.98 x the edge. The rule never under-counts (no negative excess anywhere on the scans) [numerical]",
           okb and okz, f"brackets {okb}, no under-count {okz}; {time.time() - t0:.0f} s")
    note("beta* (..island end) (|Im mu| of the crossing pair) by saddle:")
    for x in rows:
        note(x)
    # B2 what the excess is made of
    comp = {}
    for (lam, C) in LC:
        for key in PICKS:
            r = FU[(key, lam, C, +1)]
            if r['bs'] is not None:
                comp.setdefault(r['above'][:3] + (TP[key]['red'],), []).append((key, lam))
    can_ok = all(len(FU[(key, lam, C, +1)]['canon']) == TP[key]['red'] for (lam, C) in LC for key in PICKS
                 if FU[(key, lam, C, +1)]['bs'] is not None)
    allpair = all(k[1] == 0 and k[0] == k[2] == 2 for k in comp)
    report("B2 what the excess is made of: just above beta* the excess is 2 n_negnorm + n_cplx with n_W = 0 and the mode "
           "index equal to the canonical count, everywhere, and at every onset it is one complex pair crossing Re mu = 0 "
           "(n_negnorm = 0, excess 2). On the canonical-count-1 saddles (g4 = -3, -1, second r+ = 0.3, 0.2) the canonical "
           "mode is a real negative mode of positive norm on both sides of beta*: the canonical count is carried across "
           "the onset untouched. (Further above beta* a pair can land on the real axis and split into a negative-norm "
           "unstable mode and its positive-norm partner, as near the bifurcation of g4 = -1/2, C4) [numerical]",
           okc and can_ok and allpair,
           "(excess, n_negnorm, n_cplx, canonical) at the onsets: " + "; ".join(f"{k}: {len(v)}" for k, v in sorted(comp.items())))
    return FU


def run_B_shape(P, S, TP, FU):
    """B3 mechanisms along the branches, B4 the islands, B5 the negative side"""
    rows, ok = [], True
    dat = {}
    for (lam, C) in LC:
        e = edge(lam, C)
        for key in PICKS:
            r = FU[(key, lam, C, +1)]
            dat[(key, lam)] = (r['bs'], abs(r['cross'][0].imag) if r.get('cross') else None, r['close'])
    # g4 = -3: only near-edge onsets of high frequency; nothing at small hair for lam = -1/2, -0.3
    sub = [k for k in PICKS if k[0] == 'sub']
    rmin = 1.0
    for (lam, C) in LC:
        e = edge(lam, C)
        for k in sub:
            bs, fr, cl = dat[(k, lam)]
            if bs is not None:
                ok &= bs > 0.65 * e and fr > 5 and cl is None
                rmin = min(rmin, bs / e)
        th = [dat[(k, lam)][0] for k in sub if dat[(k, lam)][0] is not None]
        ok &= all(np.diff(th) < 0)
    ok &= dat[(('sub', 0), -0.5)][0] is None and dat[(('sub', 0), -0.3)][0] is None
    # g4 = -1: no threshold at phih = 0.2 for lam = -1/2, -0.3
    ok &= dat[(('g4m1', 0), -0.5)][0] is None and dat[(('g4m1', 0), -0.3)][0] is None
    # stable branches (g4 = -1/2, second): low-frequency onsets that fall from the bifurcation end
    for kind, idx in (('g4m05', [0, 1, 2]), ('second', [0, 1, 2])):
        for (lam, C) in LC[:2]:
            th = [dat[((kind, i), lam)][0] for i in idx]
            fr = [dat[((kind, i), lam)][1] for i in idx]
            ok &= all(x is not None for x in th) and all(np.diff(th) < 0) and fr[0] < 1.0
    sec = {lam: min((dat[(('second', i), lam)][0], S['second'][i].phih) for i in range(9)) for (lam, C) in LC[:2]}
    for (lam, C) in LC:
        e = edge(lam, C)
        rows.append(f"lam={lam}: " + "; ".join(
            f"{k[0]}: " + ", ".join(('-' if dat[(kk, lam)][0] is None else f"{dat[(kk, lam)][0] / e:.2f}e/{dat[(kk, lam)][1]:.1f}")
                                   for kk in PICKS if kk[0] == k[0]) for k in [('sub',), ('g4m1',), ('g4m05',), ('second',)]))
    report("B3 the shape of beta* differs by branch. g4 = -3: no threshold near the bifurcation (none at phih = 0.1 for "
           "lam = -1/2, -0.3); every onset lies above 0.65 x the W2 edge and is a pair of high frequency (|Im mu| > 5), "
           "coming earlier with the hair (E6 identifies it). g4 = -1: none at phih = 0.2 (lam = -1/2, -0.3). The stable "
           "g4 = -1/2 branch and the second potential behave like the supercritical branch: a low-frequency pair "
           "(|Im mu| < 1 at the first saddle), with beta* falling from the bifurcation end (on the second potential to a "
           "shallow minimum, as on the supercritical branch) [numerical]", ok,
           f"g4 = -3: smallest beta*/edge {rmin:.3f}; second potential: minimum beta* (and its phih) "
           + ", ".join(f"lam={lam}: {v[0]:.4f} ({v[1]:.3f})" for lam, v in sec.items()))
    note("beta*/edge / |Im mu| along each branch (saddle order as in B1):")
    for x in rows:
        note(x)
    # B4 the islands
    isl = [(k, lam, C) for (lam, C) in LC for k in PICKS if FU[(k, lam, C, +1)]['close'] is not None]
    oki = len(isl) > 0
    rows = []
    for (k, lam, C) in isl:
        r = FU[(k, lam, C, +1)]
        cc = r['cross_close']
        oki &= cc is not None and cc[1] == 0 and abs(cc[0].real) < 0.02 and abs(cc[0].imag) > 0.05
        nxt = next((bb for bb, x in zip(np.linspace(0, 0.98 * edge(lam, C), 41), r['ex']) if bb > r['close'] and x > 0), None)
        rows.append(f"{lab(k)} lam={lam}: excess on ({r['bs']:.4f}, {r['close']:.4f}), pair at entry {r['cross'][0]:.4f}, "
                    f"at exit {cc[0]:.4f}; next onset on the scan: {fmt(nxt)}")
    report("B4 islands: on some saddles the excess closes again inside the window. Each island is one complex pair that "
           "crosses Re mu = 0 into the left half-plane and back out at nonzero frequency (N = 56 confirms both ends), "
           "followed by a later onset nearer the edge [numerical]", oki, f"{len(isl)} islands")
    for x in rows:
        note(x)
    # B5 the negative side
    okn, rows = True, []
    for (lam, C) in LC:
        for k in PICKS:
            rp, rn = FU[(k, lam, C, +1)], FU[(k, lam, C, -1)]
            okn &= rn['neg'] >= 0
            if rn['bs'] is not None:
                okn &= rp['bs'] is not None and abs(rn['bs']) > rp['bs'] and rn['b56'][0] == 0 and rn['b56'][1] > 0
                rows.append(f"{lab(k)} lam={lam}: beta*(-) = {rn['bs']:.4f} against beta*(+) = {rp['bs']:.4f}")
    nneg = sum(1 for (lam, C) in LC for k in PICKS if FU[(k, lam, C, -1)]['bs'] is not None)
    report("B5 beta_E < 0 (equivalently beta_E > 0 on the mirror saddle): where it fails at all, it fails later, "
           "|beta*(-)| > beta*(+), so for phibar > 0 the binding sign is beta_E > 0 on every saddle and metric, and the "
           "threshold of the pair of mirror saddles is beta*(+) [numerical]", okn,
           f"negative-side onsets: {nneg} of {len(LC) * len(PICKS)}")
    for x in rows:
        note(x)


# =============================================================================================== C: bifurcation end

def run_C(P, S, TP, FU):
    section("C", "The bifurcation end: K(lam) of the second potential, small-amplitude thresholds, the subcritical side")
    t0 = time.time()
    kj = [('s_m15', lam, 1.0) for lam in LAMS_K] + [('s_m15', -0.5, 4.0), ('s_m15', -0.5, 0.25)] + \
         [('s_g4m05', lam, 1.0) for lam in LAMS_K]
    KK = dict(P.map(job_K, kj))
    ok = all(abs(KK[k]['q0'] - k[2]) < 1e-8 and abs(KK[k]['K1'] / KK[k]['K2'] - 1) < 1e-6 and abs(KK[k]['n56']) < 1e-8
             and KK[k]['hz'] < 1e-10 and KK[k]['gap'] > 1e-3 and abs(KK[k]['root'] / math.sqrt(k[2] / KK[k]['K2']) - 1) < 1e-6
             for k in kj)
    K15 = {lam: KK[('s_m15', lam, 1.0)]['K2'] for lam in LAMS_K}
    K10 = {lam: KK[('s_g4m05', lam, 1.0)]['K2'] for lam in LAMS_K}
    ok &= all(abs(KK[('s_m15', -0.5, C)]['K2'] / K15[-0.5] - 1) < 1e-6 for C in (4.0, 0.25))
    ok &= all(abs(K10[lam] - K10_MT[lam]) < 1e-4 for lam in LAMS_K)
    ok &= all(K15[lam] < 1 / (1 + lam) for lam in LAMS_K) and all(np.diff([K15[lam] for lam in LAMS_K]) > 0)
    b015 = {lam: math.sqrt(1 / K15[lam]) for lam in LAMS_K}
    report("C1 the second potential (m2 = -15, its own r_b = 1.064984): on Schwarzschild-AdS at r_b the hair zero mode "
           "(-box u = 15 u) has slice norm exactly C int u^2 - beta_E^2 K_15(lam) (quadratic law to 1e-6, independent of "
           "C, root at N = 56 to 1e-8), so beta0 = sqrt(C/K_15(lam)). K_15 < 1/(1 + lam) and rises with -lam, as K_10 does "
           "(K_10 recomputed on the m2 = -10 Schwarzschild-AdS at r_b = 0.800703 agrees with MT's D1 to 1e-4). The "
           "subcritical m2 = -10 branches share r_b and hence K_10 [numerical]", ok,
           "K_15(lam) = " + ", ".join(f"{lam}: {K15[lam]:.6f}" for lam in LAMS_K) + "; beta0_15 (C = 1) = "
           + ", ".join(f"{b015[lam]:.4f}" for lam in LAMS_K) + "; K_15/K_10 = "
           + ", ".join(f"{K15[lam] / K10[lam]:.4f}" for lam in LAMS_K) + f"; {time.time() - t0:.0f} s")
    note("W2 edges at C = 1: " + ", ".join(f"{lam}: {edge(lam, 1.0):.4f}" for lam in LAMS_K))
    # C2/C3 small-amplitude thresholds
    t0 = time.time()
    keys = [(k, j) for k in SMALL for j in range(3)]
    jobs = [(key, lam, 1.0, sg) for key in keys for lam in (-0.5, -0.75, -0.3) for sg in (+1, -1)]
    SM = dict(P.map(job_thr, jobs, chunksize=1))
    Kof = lambda kind: K15 if kind == 's_m15' else K10
    ph = SMALL_PH
    rows, ok2, ok3 = [], True, True
    stable = ['s_m15', 's_g4m025', 's_g4m05']
    unstable = ['s_g4m1', 's_g4m2', 's_g4m3']
    for kind in SMALL:
        for lam in (-0.5, -0.75, -0.3):
            e = edge(lam, 1.0)
            b0 = math.sqrt(1 / Kof(kind)[lam])
            thp = [SM[((kind, j), lam, 1.0, +1)]['bs'] for j in range(3)]
            thn = [SM[((kind, j), lam, 1.0, -1)]['bs'] for j in range(3)]
            frq = [abs(SM[((kind, j), lam, 1.0, +1)]['cross'][0].imag) if thp[j] is not None else None for j in range(3)]
            if kind in stable and b0 < e:
                ext = thp[0] - (thp[1] - thp[0]) * ph[0] / (ph[1] - ph[0])
                ok2 &= abs(ext / b0 - 1) < 3e-3 and thp[0] < b0 and thp[0] > thp[1] > thp[2] and \
                    all(SM[((kind, j), lam, 1.0, +1)]['b56'] == (0, 2) for j in range(2))
                ok2 &= 0.6 < (frq[1] / frq[0]) / (ph[1] / ph[0]) < 1.4
                av = None
                if thn[0] is not None:
                    av = 0.5 * (thp[0] - thn[0])
                    ok2 &= abs(av / b0 - 1) < 1e-3 and -thn[0] > b0
                rows.append(f"{kind} lam={lam}: beta0 = {b0:.5f}; beta*(+) = " + ", ".join(fmt(x) for x in thp)
                            + f" (phih = 0.02, 0.05, 0.1), linear extrapolation {ext:.5f} ({ext / b0 - 1:+.2%}); |Im mu| = "
                            + ", ".join(f"{x:.3f}" for x in frq) + "; beta*(-) = " + ", ".join(fmt(x) for x in thn)
                            + ("" if av is None else f"; (beta*(+) + |beta*(-)|)/2 at phih = 0.02: {av:.5f} "
                                                     f"({av / b0 - 1:+.3%})"))
            elif kind in stable:
                ok2 &= all(x is None or x > 0.95 * e for x in thp)
                rows.append(f"{kind} lam={lam}: beta0 = {b0:.4f} beyond the W2 edge {e:.4f}; beta*(+) = "
                            + ", ".join(fmt(x) for x in thp))
            else:
                # no bifurcation end: nothing below 0.95 x the edge; near the edge only high-frequency pairs
                for j in range(3):
                    r = SM[((kind, j), lam, 1.0, +1)]
                    ok3 &= r['bs'] is None or (r['bs'] > 0.95 * e and abs(r['cross'][0].imag) > 4)
                rows.append(f"{kind} lam={lam}: beta0 = {b0:.4f}, W2 edge {e:.4f}; beta*(+) = " + ", ".join(
                    fmt(x) + ('' if x is None else f" (|Im mu| {abs(SM[((kind, j), lam, 1.0, +1)]['cross'][0].imag):.2f})")
                    for j, x in enumerate(thp)))
    report("C2 the bifurcation end exists on the stable branches: on the second potential and on the stable subcritical "
           "branches g4 = -1/4, -1/2 (canonical count 0) the engine's beta* at phih = 0.02, 0.05, 0.1 rises toward beta0 "
           "(K_15 resp. K_10), the linear extrapolation to phih = 0 hits it to 0.3%, the crossing frequency vanishes like "
           "phih, and where beta*(-) lies inside the scan the average (beta*(+) + |beta*(-)|)/2 removes the linear term "
           "(beta*(+-) = +-beta0 - c phih + O(phih^2)) and equals beta0 to 0.1%. Where beta0 lies beyond the scan (lam = "
           "-0.3) there is no threshold near the bifurcation [numerical]", ok2, f"{time.time() - t0:.0f} s")
    for x in rows:
        if x.split()[0] in stable:
            note(x)
    report("C3 the unstable subcritical branches (g4 = -1, -2, -3: canonical count 1 from the bifurcation on) have no "
           "bifurcation end: at phih = 0.02, 0.05, 0.1 there is no excess below 0.95 x the W2 edge for lam = -1/2, -3/4, "
           "-0.3, although beta0 lies inside the window for lam = -1/2, -3/4; the only onsets are high-frequency pairs next "
           "to the edge [numerical]", ok3)
    for x in rows:
        if x.split()[0] in unstable:
            note(x)
    # C4 why: the eigenvalues near zero across beta0, and the canonical-count criterion
    b0 = math.sqrt(1 / K10[-0.5])
    fs = (0.9, 0.95, 0.98, 1.0, 1.02)
    nj = [((k, 0), -0.5, 1.0, float(f * b0)) for k in ('s_g4m3', 's_g4m1', 's_g4m05') for f in fs]
    NZ = dict(P.map(job_near0, nj))
    ok4, rows = True, []
    for k in ('s_g4m3', 's_g4m1', 's_g4m05'):
        rr = []
        for f in fs:
            v = NZ[((k, 0), -0.5, 1.0, float(f * b0))]
            low2 = sorted(v['low'], key=lambda z: abs(z[0]))[:2]
            nleft = sum(1 for z, s in low2 if z.real < 0)
            if k in ('s_g4m3', 's_g4m1'):
                ok4 &= v['ex'] == 0 and nleft == 1 and all(s > 0 for z, s in low2 if z.real < 0) and \
                    all(abs(z.imag) < 1e-10 for z, s in low2)
            else:
                ok4 &= (nleft == 0 and v['ex'] == 0) if f <= 0.95 else (nleft == 2 and v['ex'] == 2)
            rr.append(f"{f}: " + ", ".join(f"{z.real:+.4f}{z.imag:+.4f}i[{'+' if s > 0 else ('-' if s < 0 else 'c')}]"
                                            for z, s in low2) + f" (excess {v['ex']})")
        rows.append(f"{k} phih=0.02: " + "; ".join(rr))
    smk = [(k, j) for k in SMALL for j in range(3)]
    crit = all((TP[k]['full'] < 0) == (TP[k]['red'] == 1) and TP[k]['Hrr'] > 0 and TP[k]['nred'] == TP[k]['red'] and
               TP[k]['nred'] == (TP[k]['Hrr'] < 0) + TP[k]['nfull'] for k in smk)
    report("C4 why: at phih = 0.02 (lam = -1/2, beta_E = 0.9 ... 1.02 beta0) the two eigenvalues nearest zero are the "
           "lifted hair mode and its Jordan partner (A2). On g4 = -3 and -1 exactly one of them lies at Re mu < 0, real "
           "and of positive norm, on both sides of beta0 (it is the hair mode below beta0 and the partner above): the "
           "canonical count is carried across and nothing crosses. On g4 = -1/2 both have Re > 0 below and Re < 0 above "
           "(0.98 beta0 on): the excess 2. The sign of sigma_eff follows the canonical count: on all 18 small-amplitude "
           "saddles the scalar block of the reduced canonical Hessian with r+ eliminated, H_pp - H_pr H_rr^-1 H_rp, has a "
           "negative level iff the canonical count is 1 (H_rr > 0 there, Haynsworth), so the bifurcation end exists iff "
           "the branch is thermodynamically stable near the bifurcation [numerical]", ok4 and crit,
           "lowest r+-eliminated level: " + ", ".join(f"{k[0]}[{k[1]}] {TP[k]['full']:+.5f}" for k in smk if k[1] == 0))
    for x in rows:
        note(x)
    return K10, K15, SM


# =============================================================================================== D: M2 and M1

def run_D(P, S, TP, FU, SM, K10):
    section("D", "M2 (the (t, p) system on the physical slice) and M1 against the engine")
    t0 = time.time()
    keys = PICKS + [(k, j) for k in SMALL for j in range(2)]
    jobs = [(key, lam, C) for (lam, C) in LC for key in keys]
    MR = dict(P.map(job_m2thr, jobs, chunksize=1))
    # D1 the mode index
    ok = all(MR[(k, lam, C)]['index0'] == TP[k]['nSp'] and MR[(k, lam, C)]['nN0'] == 40 and MR[(k, lam, C)]['dim'] == 80
             for (lam, C) in LC for k in keys)
    ok &= all(TP[k]['nSp'] == (1 if TP[k]['sigma1'] < 0 else 0) for k in keys)
    mism = [k for k in keys if TP[k]['nSp'] != TP[k]['red']]
    report("D1 M2's mode index at beta_E = 0 is n_-(S_p) = [sigma1 < 0], the (t, p) system's: 1 on the g4 = -3 saddles "
           "with theta1 > 0 (phih <= 1.0) and on g4 = -3 at small amplitude, 0 elsewhere; n_-(N_d) = N and dim = 2N. It "
           "differs from the canonical count on the theta1 < 0 saddles of the unstable branches (g4 = -3 phih >= 1.05, "
           "g4 = -1, small g4 = -1, -2) and on the canonical-count-1 saddles of the second potential [numerical]", ok,
           "index != canonical on: " + ", ".join(lab(k) for k in mism))
    # D2 thresholds
    rel, rows, ok = {}, [], True
    for (lam, C) in LC:
        r_ = []
        for k in PICKS:
            m, fe = MR[(k, lam, C)], FU[(k, lam, C, +1)]['bs']
            if m['bs'] is not None:
                ok &= m['b56'][0] == 0 and m['b56'][1] > 0
            if fe is not None and m['bs'] is not None:
                rel[(k, lam)] = m['bs'] / fe - 1
            r_.append(f"{lab(k)}: {fmt(fe)} / M2 {fmt(m['bs'])} / M1 {fmt(m['m1'])}")
        rows.append(f"lam={lam} C={C}: engine / M2 / M1: " + "; ".join(r_))
    above = max(rel.values())
    bound = all(MR[(k, lam, C)]['bs'] is not None for (lam, C) in LC for k in PICKS if FU[(k, lam, C, +1)]['bs'] is not None)
    falsea = [(k, lam) for (lam, C) in LC for k in PICKS if FU[(k, lam, C, +1)]['bs'] is None and MR[(k, lam, C)]['bs'] is not None]
    mis_k = [k for k in PICKS if TP[k]['nSp'] != TP[k]['red'] and k[0] != 'second']
    good_k = [k for k in PICKS if k not in mis_k]
    r_good = [v for (k, lam), v in rel.items() if k in good_k]
    r_mis = [v for (k, lam), v in rel.items() if k in mis_k]
    ok &= bound and above < 0.0015 and min(r_good) > -0.2 and min(r_mis) < -0.9 and len(falsea) > 0
    report("D2 M2's first crossing against the engine's beta*: wherever the engine has a threshold M2 has one, at most 0.1% "
           "above it, so to that accuracy M2 is a lower bound on all 25 saddles x 3 metrics. Its accuracy splits by "
           "class: on the branches that are stable near the bifurcation (g4 = -1/2 and the second potential, as on the "
           "supercritical branch) and on the g4 = -3 saddles with theta1 > 0 (where its index n_-(S_p) = 1 is the canonical "
           "count) it is within 17%; on the theta1 < 0 saddles of the unstable branches (g4 = -3 phih >= 1.05, g4 = -1) it "
           "crosses far too early, down to 5% of the engine's beta* (g4 = -3, lam = -3/4), and it flags thresholds where the "
           "engine has none inside the window. M1 (the corner pencil at (C/s, beta_E/s)) lies above the engine on the "
           "stable branches and far below it on g4 = -3 with theta1 < 0 [numerical]", ok,
           f"M2/engine - 1: index-matching saddles {min(r_good):+.1%} ... {max(r_good):+.1%}; theta1 < 0 unstable saddles "
           f"{min(r_mis):+.1%} ... {max(r_mis):+.1%}; max above {above:+.2%}; false alarms (engine none in the scan): "
           + ", ".join(f"{lab(k)} lam={lam}" for k, lam in falsea) + f"; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D3 the bifurcation end in M2
    ok, rows = True, []
    for kind in [k for k in SMALL if k != 's_m15']:
        for lam in (-0.5, -0.75):
            b0 = math.sqrt(1 / K10[lam])
            m2b = [MR[((kind, j), lam, 1.0)]['bs'] for j in range(2)]
            eng = [SM[((kind, j), lam, 1.0, +1)]['bs'] for j in range(2)]
            s1 = TP[(kind, 0)]['sigma1']
            if s1 > 0:
                ok &= all(x is not None and 0.9 * b0 < x < b0 for x in m2b)
            else:
                ok &= all(x is None or x > 0.95 * edge(lam, 1.0) for x in m2b)
            rows.append(f"{kind} lam={lam} (sigma1(0.02) = {s1:+.5f}, canonical {TP[(kind, 0)]['red']}): beta0 = {b0:.4f}; "
                        f"M2 " + ", ".join(fmt(x) for x in m2b) + "; engine " + ", ".join(fmt(x) for x in eng)
                        + " (phih = 0.02, 0.05)")
    report("D3 M2's own bifurcation end follows sigma1, the trace-dressed scalar level, not the canonical count: at "
           "phih = 0.02, 0.05 M2 crosses just below beta0 on g4 = -1/4, -1/2, -1, -2 (sigma1 > 0, theta1 < 0) and not on "
           "g4 = -3 (sigma1 < 0). On g4 = -1 and -2 (canonical count 1, sigma_eff < 0) this is a false alarm: the engine "
           "has no bifurcation end there (C3). M2 lacks the York TT sector, which carries the r+ direction that keeps the "
           "full hair level negative [numerical]", ok)
    for x in rows:
        note(x)
    return MR


# =============================================================================================== E: the corner

def run_E(P, S, TP, FU=None):
    section("E", "The corner with beta_E != 0: the corner pencil (A, M x [[-1, b], [b, rho]]) and the engine")
    t0 = time.time()
    CR = dict(P.map(job_corner, CORNER))
    ok, rows = True, []
    BS = [-2.0, -1.0, -0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    dev56 = 0.0
    for k in CORNER:
        c = CR[k]
        th = TP[k]['theta1']
        rsv = [c['rs'][b][0] for b in BS]
        ok &= c['bz'] is not None and c['mono'] and (c['bz'] < 0) == (th < 0)
        prs = [(b, x) for b, x in zip(BS, rsv) if x is not None]
        ok &= all(x2 > x1 for (b1, x1), (b2, x2) in zip(prs, prs[1:]))
        far = [b for b in BS if abs(b - c['bz']) > 0.02 * max(1.0, abs(c['bz']))]
        ok &= all(c['rs'][b][0] is None for b in far if b < c['bz']) and \
            all(c['rs'][b][0] is not None for b in far if b > c['bz'])
        ok &= all(v == 2 for b, v in c['inside'].items() if b <= 2.0)
        for b, x56 in c['rs56'].items():
            x40 = c['rs'][b][0]
            ok &= (x40 is None) == (x56 is None)
            if x40 is not None:
                dev56 = max(dev56, abs(x56 / x40 - 1))
        if th < 0:
            ok &= abs(c['rs'][0.0][0] / TP[k]['rho'] - 1) < 1e-6
        rows.append(f"{lab(k)} (theta1 {th:+.3f}): b_z = {c['bz']:+.5f}; rho*(b) = " + ", ".join(
            f"{b:g}: {fmt(x, 4)}" for b, x in zip(BS, rsv)))
    ok &= dev56 < 1e-4
    report("E1 the corner pencil with beta_E = b s on 11 saddles (lens saddles of g4 = -3, -1, -1/2; controls: g4 = -3 with "
           "theta1 > 0, two supercritical, two second-potential): for each saddle there is one b_z at which the lens is "
           "born at rho -> 0+; for b > b_z the excess is 2 for rho < rho*(b) and 0 above, with rho*(b) increasing in b, and "
           "for b < b_z there is none at any rho in [1e-7, 1e4]. b_z < 0 exactly on the theta1 < 0 saddles (at b = 0, "
           "rho*(0) is EB's corner slope to 1e-6), b_z > 0 on the A_pp > 0 saddles and on the theta1 > 0 saddle. So for "
           "phibar > 0, beta_E > 0 widens the lens and creates one on the A_pp > 0 saddles, and beta_E < 0 shrinks it and "
           "closes it at b_z. N = 56 reproduces rho*(b) [numerical]", ok,
           f"max |rho*_56/rho*_40 - 1| = {dev56:.1e}; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # E2 the corner theorem with beta_E = b s
    t0 = time.time()
    cases = [(('sub', 13), -0.25), (('sub', 13), 0.5), (('sub', 13), 2.0), (('superc', 0), 0.5), (('superc', 0), 1.0),
             (('superc', 0), 2.0), (('second', 3), 1.0), (('g4m05', 1), 1.0), (('g4m1', 2), 0.5), (('sub', 2), 16.0),
             (('superc', 0), -1.0), (('sub', 2), 2.0)]
    SV = (5e-4, 1e-3, 2e-3)
    jobs = [(k, s, b) for (k, b) in cases for s in SV]
    EN = dict(P.map(job_cstar_b, jobs, chunksize=1))
    ok, rows, devs = True, [], []
    for (k, b) in cases:
        rs = CR[k]['rs'][b][0]
        ee = [EN[(k, s, b)] for s in SV]
        if rs is None:
            ok &= all(e[0] is None and e[1] == 0 for e in ee)
            rows.append(f"{lab(k)} b={b}: corner pencil none; engine none at s = 5e-4, 1e-3, 2e-3")
            continue
        y = [e[0] for e in ee]
        ok &= all(e[1] > 0 and e[2] == 0 for e in ee)
        s1, s2, s3 = SV                                            # quadratic (Lagrange) extrapolation to s = 0
        ext = y[0] * s2 * s3 / ((s1 - s2) * (s1 - s3)) + y[1] * s1 * s3 / ((s2 - s1) * (s2 - s3)) + \
            y[2] * s1 * s2 / ((s3 - s1) * (s3 - s2))
        lin = y[0] - (y[1] - y[0]) * s1 / (s2 - s1)
        devs.append(abs(ext / rs - 1))
        ok &= abs(ext / rs - 1) < 2e-5
        rows.append(f"{lab(k)} b={b}: rho*(b) = {rs:.6f}; engine C*/s = " + ", ".join(f"{x:.6f}" for x in y)
                    + f" (s = 5e-4, 1e-3, 2e-3); extrapolated {ext:.6f} ({ext / rs - 1:+.1e}; linear from the first two "
                      f"{lin / rs - 1:+.1e})")
    report("E2 the corner theorem with beta_E != 0: as (s, C, beta_E) -> 0 with C = rho s and beta_E = b s the LMS excess "
           "becomes the corner pencil's. The engine's lens boundary C*(s)/s at s = 5e-4, 1e-3, 2e-3, extrapolated to s = 0 "
           "(quadratic), equals rho*(b) to 2e-5 relative on 10 cases (lens saddles at b < 0 and b > 0, A_pp > 0 saddles "
           "beyond b_z, the theta1 > 0 saddle at b = 16 > b_z), and where the corner pencil has no lens (b < b_z) the engine "
           "has none [numerical]", ok, f"max |extrapolated/rho* - 1| = {max(devs):.1e}; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # E3 the definite-block bound
    ok, rows = True, []
    for k in CORNER:
        c, th = CR[k], TP[k]['theta1']
        lem = c['lem']
        if TP[k]['sigma1'] < 0:
            ok &= lem is None
        if lem is not None:
            ok &= lem[1] <= c['bz'] + 1e-9
            if TP[k]['nHpp'] == 0:
                ok &= lem[0] is not None and lem[0] < 0 < lem[1]
        rows.append(f"{lab(k)} (sigma1 {TP[k]['sigma1']:+.4f}, A_pp min {TP[k]['nu1']:+.4f}): H++ > 0 on "
                    + ("nothing" if lem is None else f"({fmt(lem[0], 5)}, {lem[1]:+.5f})") + f"; b_z = {c['bz']:+.5f}"
                    + ("" if lem is None else f"; b_z - b+ = {c['bz'] - lem[1]:.5f}"))
    gaps = [CR[k]['bz'] - CR[k]['lem'][1] for k in CORNER if CR[k]['lem'] is not None]
    report("E3 the definite-block bound (A3): {b: H++(b) > 0} is an interval (H++ is concave in b), empty where sigma1 < 0, "
           "and it always lies below the lens birth point, b+ < b_z: on the A_pp > 0 saddles it contains b = 0, so the "
           "beta_E != 0 corner is provably safe for b in (b-, b+) and fails for b > b_z; on lens saddles it proves that the "
           "lens is closed on a b-interval below b_z where it exists. It is nearly sharp: b_z - b+ = 0.005 ... 0.06, "
           "except on g4 = -3 at phih = 2.0 [numerical]", ok and min(gaps) > 0,
           "b_z - b+ = " + ", ".join(f"{x:.4f}" for x in gaps))
    for x in rows:
        note(x)
    # E4 s << beta_E
    t0 = time.time()
    fj = [(k, s, sg * 0.005, kap) for k in (('sub', 13), ('superc', 0), ('sub', 2)) for s in (2.5e-4, 5e-4)
          for kap in (0.05, 0.2, 0.5, 1.0, 2.0) for sg in (+1, -1)]
    FX = dict(P.map(job_fix, fj, chunksize=2))
    agree = all(FX[j][0] == FX[j][4] for j in fj)
    negs = all(FX[j][0] == 0 for j in fj if j[2] < 0)
    comp = all(FX[j][0] == FX[j][2] and FX[j][1] == 0 and FX[j][3] == 0 for j in fj)
    conv = all(a == b for k in CORNER for a, b in CR[k]['conv'].values())
    lim_pos = all(CR[k]['lim'][0] >= CR[k]['lim'][1] >= CR[k]['lim'][2] >= CR[k]['lim'][3] and CR[k]['lim'][0] >= 10 for k in CORNER)
    lim_neg = all(x == 0 for k in CORNER for x in CR[k]['limneg'])
    grow = all(CR[k]['large'][1e4][0] >= CR[k]['large'][100.0][0] >= CR[k]['large'][10.0][0] for k in CORNER)
    ok = agree and negs and comp and conv and lim_pos and lim_neg and grow
    report("E4 s << beta_E (b = beta_E/s -> infinity at fixed kappa = C/beta_E): the engine at beta_E = +-0.005, s = 2.5e-4 "
           "and 5e-4 (b = 20, 10) agrees with the corner pencil at (C/s, beta_E/s) at all 60 points; for beta_E > 0 its "
           "excess is complex pairs only (up to 6 here), for beta_E < 0 it is 0. The limit pencil (A, [[0, X], [X, kappa P]]) "
           "has an excess that grows as kappa -> 0 (>= 10 at kappa = 0.01 on every saddle, N = 40 and 56 agree), and the "
           "corner pencil's count grows with b toward it: for beta_E > 0 the corner of the window fails on every saddle, "
           "with an excess that grows without bound as (s + C)/beta_E -> 0; for beta_E < 0 nothing fails [numerical]", ok,
           f"engine = corner pencil {agree}; kappa* (limit pencil, last excess) = " + ", ".join(
               f"{lab(k)}: {fmt(CR[k]['kstar'], 3)}" for k in CORNER) + f"; {time.time() - t0:.0f} s")
    for k in CORNER:
        note(f"{lab(k)}: limit-pencil excess at kappa = 0.01, 0.05, 0.2, 1, 3: {CR[k]['lim']}; corner pencil at rho = kappa b, "
             f"b = 10, 100, 1e4: {CR[k]['large'][10.0]}, {CR[k]['large'][100.0]}, {CR[k]['large'][1e4]}")
    # E5 the lens at fixed beta_E on g4 = -3, phih = 1.3
    t0 = time.time()
    key = ('sub', 13)
    svals = np.geomspace(2e-4, 0.08, 12)
    cvals = np.geomspace(1e-6, 0.1, 16)
    betas = (-0.01, -0.003, 0.0, 0.003, 0.01)
    gj = [(key, float(s), b, float(C)) for b in betas for s in svals for C in cvals]
    GR = dict(P.map(job_grid, gj, chunksize=8))
    corner_rows = [s for s in svals if s <= 2e-3]
    g = lambda b, s, C: GR[(key, float(s), b, float(C))]
    cells = [(b, s, C) for b in betas for s in corner_rows for C in cvals if g(b, s, C)[0] is not None]
    dis = [(b, s, C) for (b, s, C) in cells if g(b, s, C)[0] != g(b, s, C)[1]]
    dis_bd = [(b, s, C) for (b, s, C) in dis if g(b, s, C)[0] in g(b, s, C)[2]]
    ok = len(dis) == len(dis_bd) and len(dis) <= 0.05 * len(cells)
    # beta > 0: the lens touches the C axis at s -> 0 with a growing excess; beta < 0: it leaves the corner
    first_row = {b: [g(b, svals[0], C)[0] for C in cvals if g(b, svals[0], C)[0] is not None] for b in betas}
    ok &= max(first_row[0.01]) > max(first_row[0.003]) > max(first_row[0.0]) == 2 and max(first_row[-0.003]) == 0
    bz = CR[key]['bz']
    ok &= all(g(b, s, C)[0] in (0, None) for b in (-0.01, -0.003) for s in svals if s < 0.9 * abs(b) / abs(bz)
              for C in cvals)
    ok &= all(any(g(b, s, C)[0] == 2 for s in svals for C in cvals) for b in (-0.01, -0.003))
    report("E5 the lens at fixed beta_E (g4 = -3, phih = 1.3; 12 values of s from 2e-4 to 0.08 x 16 values of C from 1e-6 "
           "to 0.1, beta_E = -0.01, -0.003, 0, 0.003, 0.01): in the corner rows (s <= 2e-3) the engine's excess equals the "
           "corner pencil's at (C/s, beta_E/s) on every in-window cell except a few within 15% in C of one of the corner "
           "pencil's boundaries (between excess levels). For beta_E > 0 the lens no longer closes on the C axis: at s -> 0 "
           "it fails up to C ~ kappa* beta_E with an excess that grows with beta_E/s; for beta_E < 0 it leaves the corner "
           "(no failure for s < |beta_E|/|b_z|) and survives only away from it. The far end (s ~ s* = 0.057) is not the "
           "corner pencil's [numerical, sampled]", ok,
           f"{len(cells) - len(dis)}/{len(cells)} corner cells agree, {len(dis_bd)} of the other {len(dis)} lie on a "
           f"boundary; max excess at s = 2e-4: " + ", ".join(f"beta {b}: {max(first_row[b])}" for b in betas)
           + f"; {time.time() - t0:.0f} s")
    for b in betas:
        note(f"beta_E = {b}: rows s = " + ", ".join(f"{s:.1e}" for s in svals) + "; columns C = 1e-6 ... 0.1 (16, log)")
        for s in svals:
            row = "".join('.' if GR[(key, float(s), b, float(C))][0] is None else
                          ('x' if GR[(key, float(s), b, float(C))][0] > 9 else str(GR[(key, float(s), b, float(C))][0]))
                          for C in cvals)
            cp = "".join('.' if GR[(key, float(s), b, float(C))][1] is None else
                         ('x' if GR[(key, float(s), b, float(C))][1] > 9 else str(GR[(key, float(s), b, float(C))][1]))
                         for C in cvals)
            note(f"   s={s:.2e}: engine {row}   corner pencil {cp}")
    run_E6(P, FU)
    return CR


def run_E6(P, FU):
    """E6 the beta_E = 0 lens and the C = 1 threshold on the lens saddle: failing C at fixed s as beta_E grows"""
    t0 = time.time()
    key = ('sub', 13)
    Cs = sorted(list(np.geomspace(1e-4, 2.0, 26)) + [1.0])
    RD = {0.05: (-0.05, -0.02, 0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 0.85),
          0.25: (-0.3, 0.0, 0.6, 0.8, 0.9, 0.95, 1.05)}
    jobs = [(key, s, b, float(C)) for s, bs in RD.items() for b in bs for C in Cs]
    ST = dict(P.map(job_strip, jobs, chunksize=6))
    ok, cup, fq, rows, larger = True, {}, {}, [], 0
    for s, bs in RD.items():
        for b in bs:
            inw = [(C, ST[(key, s, b, float(C))]) for C in Cs if ST[(key, s, b, float(C))] is not None]
            fail = [C for C, v in inw if v[0] > 0]
            ok &= all(v[0] > 0 for C, v in inw[:len(fail)])                 # an initial segment of the window
            ok &= all(v[0] == 0 or v[1] > 0 for C, v in inw)                # the corner pencil contains it
            larger += sum(1 for C, v in inw if v[0] == 0 and v[1] > 0)
            cup[(s, b)] = max(fail) if fail else None
            fq[(s, b)] = next((v[2] for C, v in inw if C == cup[(s, b)]), None)
            rows.append(f"s={s} beta={b:+.2f}: engine " + "".join(
                '.' if ST[(key, s, b, float(C))] is None else
                ('x' if ST[(key, s, b, float(C))][0] > 9 else str(ST[(key, s, b, float(C))][0])) for C in Cs)
                + "  corner pencil " + "".join(
                '.' if ST[(key, s, b, float(C))] is None else
                ('x' if ST[(key, s, b, float(C))][1] > 9 else str(ST[(key, s, b, float(C))][1])) for C in Cs)
                + f"  C_up {fmt(cup[(s, b)], 4)}, |Im mu| at C_up {fmt(fq[(s, b)], 1)}")
    c1 = lambda s, b: ST[(key, s, b, 1.0)]
    g = [0.2, 0.3, 0.4, 0.6, 0.8, 0.85]
    ok &= cup[(0.05, 0.0)] is not None and 0.01 < cup[(0.05, 0.0)] < 0.03
    ok &= all(cup[(0.05, b)] is None for b in (-0.05, 0.02, 0.05, 0.1, 0.15))
    ok &= all(cup[(0.05, b)] is not None for b in g) and all(np.diff([cup[(0.05, b)] for b in g]) >= 0)
    ok &= all(np.diff([fq[(0.05, b)] for b in g]) < 0)
    ok &= c1(0.05, 0.8)[0] == 0 and c1(0.05, 0.85)[0] > 0
    ok &= all(cup[(0.25, b)] is None for b in (-0.3, 0.0, 0.6))
    g2 = [0.8, 0.9, 0.95, 1.05]
    ok &= all(cup[(0.25, b)] is not None for b in g2) and all(np.diff([cup[(0.25, b)] for b in g2]) >= 0)
    ok &= c1(0.25, 0.95)[0] == 0 and c1(0.25, 1.05)[0] > 0 and larger > 0
    if FU is not None:
        ok &= 0.8 < FU[(key, -0.3, 1.0, +1)]['bs'] < 0.85 and 0.95 < FU[(key, -0.5, 1.0, +1)]['bs'] < 1.05
    report("E6 the beta_E = 0 lens and the C = 1 threshold on the same saddle (g4 = -3, phih = 1.3; 27 values of C from 1e-4 "
           "to 2, with C = 1, at fixed s as beta_E grows): at every (s, beta_E) the failing C form an initial segment of the "
           "in-window range, up to C_up(beta_E). Near the lens's far end (s = 0.05 < s* = 0.057) the beta_E = 0 lens "
           "(C_up ~ 0.02) closes for small |beta_E| of either sign (nothing at beta_E = -0.05 or at +0.02 ... +0.15); from "
           "beta_E = 0.2 a failure region attached to small C (and, once the window cuts in, to the W2 edge) grows with "
           "beta_E, its edge frequency falling (~75 -> 18), and C = 1 fails from between 0.80 and 0.85 on: the C = 1 "
           "threshold of B1 (0.806 at lam = -0.3) is the edge of this region. At s = 0.25 (beyond s*) nothing fails up to "
           "beta_E = 0.6, then the same region grows and passes C = 1 between 0.95 and 1.05 (B1: 0.992 at lam = -1/2). The "
           "corner pencil's failing set contains the engine's on every row and is strictly larger: M1 is conservative here "
           "[numerical, sampled]", ok,
           f"{len(jobs)} points; corner pencil fails where the engine does not at {larger}; {time.time() - t0:.0f} s")
    note("C = " + " ".join(f"{c:.1e}" for c in Cs))
    for x in rows:
        note(x)


# =============================================================================================== main

def main(argv):
    t00 = time.time()
    sel = [s.upper() for s in argv] or list('ABCDE')
    if 'A' in sel:
        run_A()
    t0 = time.time()
    kinds = list(BRANCH) + ['superc'] + list(SMALL)
    cache = os.environ.get('SUBMIX_CACHE')                         # development only: saddles and (t, p) data
    if cache and os.path.exists(cache):
        with open(cache, 'rb') as fh:
            S, RB, TP = pickle.load(fh)
        note(f"saddles and (t, p) data read from {cache}")
    else:
        with Pool(min(len(kinds), max(1, (os.cpu_count() or 2) - 1))) as P0:
            built = dict(P0.map(job_build, kinds))
        S, RB, TP = {}, {k: v['rb'] for k, v in built.items()}, None
        for k, v in built.items():
            S[k] = v['pts']
            if 'triv' in v:
                S[k + '_triv'] = v['triv']
    note("saddles: " + "; ".join(f"{k} (m2, g4) = {BRANCH.get(k, SMALL.get(k, (-10.0, 1.0)))}, r_b = {RB[k]:.6f}, "
                                 f"canonical counts {[sd.red for sd in S[k]]}" for k in kinds) + f"; {time.time() - t0:.0f} s")
    SAD.update(S)
    blob = pickle.dumps(S)
    nproc = max(1, (os.cpu_count() or 2) - 1)
    with Pool(nproc, initializer=_init_worker, initargs=(blob,)) as P:
        t0 = time.time()
        keys = sorted(set(PICKS + CORNER + [(k, j) for k in SMALL for j in range(3)]))
        if TP is None:
            TP = dict(P.map(job_tp, keys))
            if cache:
                with open(cache, 'wb') as fh:
                    pickle.dump((S, RB, TP), fh)
        note(f"(t, p) data and reduced-action blocks on {len(TP)} saddles: {time.time() - t0:.0f} s")
        for k in keys:
            d = TP[k]
            note(f"{k[0]}[{k[1]}] phih={d['phih']:.3f} r+={d['rp']:.3f}: canonical {d['red']}, nu1 {d['nu1']:+.4f}, "
                 f"sigma1 {d['sigma1']:+.4f}, theta1 {d['theta1']:+.4f}, rho* {fmt(d['rho'], 5)}; reduced action: "
                 f"H_rr {d['Hrr']:+.2f}, lowest level at fixed r+ {d['fixed']:+.4f}, with r+ eliminated {d['full']:+.4f}")
        if 'A' in sel:
            _CURRENT[0] = 'A'
            run_A4(P, S, TP)
        FU = run_B(P, S, TP) if set(sel) & set('BD') else None
        if FU is not None:
            run_B_shape(P, S, TP, FU)
        if set(sel) & set('CD'):
            K10, K15, SM = run_C(P, S, TP, FU)
        if 'D' in sel:
            run_D(P, S, TP, FU, SM, K10)
        if 'E' in sel:
            run_E(P, S, TP, FU)
    finish(t00)


def finish(t00):
    print("\n" + "=" * 110)
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} pass, {f} fail")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks pass, {time.time() - t00:.0f} s")


if __name__ == '__main__':
    main(sys.argv[1:])
