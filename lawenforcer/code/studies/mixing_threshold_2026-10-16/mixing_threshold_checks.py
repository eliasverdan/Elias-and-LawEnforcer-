"""The trace-scalar mixing threshold beta_E* on hairy saddles: the (t, p) system with beta_E != 0 (16 Oct 2026).

Follow-up of ../einstein_block_diagonal_2026-10-15/ (its NOTE.md next step 2) and ../matter_window_hairy_2026-10-15/
(its section 3.8 and check E3). Einstein-frame metrics
    G = G_lam(h, h) + 2 beta_E p tr h + C p^2        (omega = 1, K0 = 1),   s = -(1 + n lam)/n,
on the 12 supercritical saddles (m2 = -10, g4 = 1) of LMS's cavity. beta* = the smallest beta_E with an LMS excess.
Two models of the (t, p) sector:
  M1 (the brief's model): the pure-trace pencil (A, N_tp). A = Hess on h = t g/n plus p with t = p = 0 at the wall
     (EB.tp_blocks); N_tp = [[-s T, beta X], [beta X^T, C P]], T = int t^2, P = int p^2, X = int t p.
  M2: the (t, p) system on the physical slice. The explicit slice S (EB.slice_pencil) is restricted to
     S n span{pure trace, p, L_xi g}: pure trace plus scalar modulo gauge (the York TT part set to zero). Its Hessian
     is A again (gauge invariance); its norm is N_tp - D, where D = B G^-1 B^T is the gauge dressing (B: the norm
     between (t, p) and the gauge directions, G: the gauge block). M1 is M2 with D = 0.
Run
    python mixing_threshold_checks.py              (all sections)
    python mixing_threshold_checks.py A B          (selected sections)
Sections: A exact structure, B the engine's threshold, C the pure-trace pencil M1, D the bifurcation end, E the physical
(t, p) system M2, F coupling switches. Sections C-F use the results of the earlier ones, which then run too. It imports ../matter_window_hairy_2026-10-15/matter_window_hairy_checks.py (HW:
engine, saddles, reduced action) and ../einstein_block_diagonal_2026-10-15/einstein_block_diagonal_checks.py (EB:
tp_blocks, slice_pencil) and runs on all cores but one.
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
sys.path.insert(0, os.path.join(HERE, '..', 'matter_window_hairy_2026-10-15'))
sys.path.insert(0, os.path.join(HERE, '..', 'einstein_block_diagonal_2026-10-15'))
import matter_window_hairy_checks as HW                       # noqa: E402
import einstein_block_diagonal_checks as EB                   # noqa: E402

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


# =============================================================================================== metrics and data
LC = [(-0.5, 1.0), (-0.3, 1.0), (-0.75, 1.0), (-0.5, 4.0)]          # the hairy note's E3
LC_NEW = [(-0.4, 1.0), (-0.6, 1.0), (-0.5, 0.25)]                    # used to build nothing
E3_LOG = {(-0.5, 1.0): [1.11, 0.94, 0.86, 0.69, 0.69, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60],
          (-0.3, 1.0): [None, None, 0.93, 0.80, 0.66, 0.66, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60],
          (-0.75, 1.0): [0.84, 0.73, 0.63, 0.63, 0.63, 0.63, 0.63, 0.63, 0.63, 0.63, 0.63, 0.53],
          (-0.5, 4.0): [None] * 9 + [1.70, 1.70, 1.70]}             # the hairy note's log, E3 (first grid beta with an excess)
LAMS_K = [-0.26, -0.3, -0.4, -0.5, -0.6, -0.75, -0.9]
SAD = {}


def edge(lam, C):
    """beta_E at the W2 = 0 edge of the window (K0 = 1)"""
    return math.sqrt((1 + lam) * C - (1 + n * lam))


def fmt(x, d=4):
    return '-' if x is None else f"{x:.{d}f}"


def first_onset(f, grid, tol=2e-4):
    """first beta in the grid with f > 0, refined by bisection against the previous grid point"""
    ex = [f(b) for b in grid]
    k = next((i for i, e in enumerate(ex) if e > 0), None)
    if k is None:
        return None, ex
    if k == 0:
        return float(grid[0]), ex
    lo, hi = grid[k - 1], grid[k]
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi), ex


# =============================================================================================== saddles

def job_build(kind):
    t0 = time.time()
    if kind == 'super':
        br = HW.Branch(HW.Pot(-10.0, 1.0))
        pts = [br.at_phih(ph) for ph in HW.SUPER_PHIH] + [br.at_rp(rp) for rp in HW.SUPER_RP]
        out = dict(rb=br.rb, pts=pts)
    elif kind == 'small':
        br = HW.Branch(HW.Pot(-10.0, 1.0))
        out = dict(rb=br.rb, triv=br.trivial_b, pts=[br.at_phih(ph, step=0.01) for ph in (0.02, 0.05)])
        out['triv'].red = HW.reduced_info(out['triv'])[0]
        pts = out['pts']
    else:                                                          # the lens saddle of EB (g4 = -3, phih = 1.3)
        br = HW.Branch(HW.Pot(-10.0, -3.0))
        pts = [br.at_phih(1.3, step=0.02)]
        out = dict(rb=br.rb, pts=pts)
    for i, sd in enumerate(pts):
        sd.red = HW.reduced_info(sd)[0]
        sd.kind, sd.idx = kind, i
    out['t'] = time.time() - t0
    return kind, out


def _init_worker(blob):
    SAD.update(pickle.loads(blob))
    HW.engine('E')


def lab(sd):
    return f"r+={sd.rp:.3f}/phih={sd.phih:.3f}"


# =============================================================================================== forms and models

def forms_b(sd, lam, bE, C, N=40):
    """EB.forms with trace-scalar mixing bE (omega = 1): Hess, norm, gauge forms, and 'L', the collocated LMS slice
    condition (P^dag v)_r = 0 at every node plus the wall data a = c = p = 0"""
    pot = sd.pot
    dom = HW.Domain(sd.rp, sd.r0, N)

    def bgv(rr):
        v = sd.at(rr)
        phE = v['ph']
        return dict(sig=v['sig'], V=v['V'], ph=phE, U=[pot.V(phE[0]), pot.V1(phE[0]), pot.V2(phE[0])])

    def met(rr):
        o, z = np.ones_like(rr), np.zeros_like(rr)
        return dict(om=[o, z], be=[bE * o, z], ce=[C * o])
    E = HW.engine('E')
    consts = (lam, HW.F0V, 1.0, 0.0)
    rw = np.array([sd.r0])
    M = E.build(dom, bgv(dom.rq), met(dom.rq), bgv(rw), met(rw), consts)
    rn = dom.r1 + (dom.r2 - dom.r1) * (dom.x + 1) / 2
    args = E._args(bgv(rn), met(rn), rn, consts)
    N1 = N + 1
    Dp = [np.eye(N1), dom.Du]
    L = np.zeros((N1, 4 * N1))
    for (k, p, fn) in E.gbc:
        cv = np.asarray(fn(*args), dtype=float) * np.ones(N1)
        L[:, k * N1:(k + 1) * N1] += cv[:, None] * Dp[p]
    rows = [L]
    for k in (0, 2, 3):                                            # node 0 is the wall
        e = np.zeros((1, 4 * N1))
        e[0, k * N1] = 1.0
        rows.append(e)
    M['L'] = np.vstack(rows)
    M['N'] = N
    M['rn'] = rn
    M['Du'] = dom.Du
    return M


def trace_p_vecs(N):
    """nodal pure-trace vectors (a = b = c = t/4) and scalar vectors"""
    N1 = N + 1
    Wt = np.zeros((4 * N1, 2 * N1))
    for k in range(3):
        Wt[k * N1:(k + 1) * N1, :N1] = 0.25 * np.eye(N1)
    Wt[3 * N1:, N1:] = np.eye(N1)
    return Wt


def tp_blocks_b(sd, N=40):
    """EB.tp_blocks (A, T, P on pure trace + p, t = p = 0 at the wall) plus the cross mass X = int t p"""
    B = EB.tp_blocks(sd, N)
    keep = [j for j in range(2 * (N + 1)) if j not in (0, N + 1)]
    Tm = trace_p_vecs(N)[:, keep]
    Y = Tm.T @ forms_b(sd, -0.25, 1.0, 0.0, N)['norm'] @ Tm      # the norm 2 p t on pure trace + p
    it, ip = np.arange(N), np.arange(N, 2 * N)
    B['X'] = 0.5 * (Y[np.ix_(it, ip)] + Y[np.ix_(ip, it)].T)
    B['Yres'] = max(float(np.max(np.abs(Y[np.ix_(it, it)]))), float(np.max(np.abs(Y[np.ix_(ip, ip)]))))
    return B


def Ntp(B, s, bE, C):
    N = B['N']
    Nm = np.zeros((2 * N, 2 * N))
    Nm[:N, :N] = -s * B['T']
    Nm[N:, N:] = C * B['P']
    Nm[:N, N:] = bE * B['X']
    Nm[N:, :N] = bE * B['X'].T
    return Nm


def inertia(X, tol=1e-11):
    e = np.linalg.eigvalsh((X + X.T) / 2)
    sc = max(1.0, float(np.max(np.abs(e))))
    return int(np.sum(e < -tol * sc)), int(np.sum(e > tol * sc))


def pencil(Hm, Nm):
    """eigenvalues, count #(Re < 0), mode index n_-(H) - n_-(N), excess = count - index"""
    w = sla.eig(Hm, Nm, right=False)
    w = w[np.isfinite(w)]
    cnt = int(np.sum(w.real < 0))
    mi = inertia(Hm)[0] - inertia(Nm)[0]
    return dict(mu=w, n=cnt, index=mi, excess=cnt - mi, nN=inertia(Nm)[0])


def gauge_vecs(sd, M):
    """nodal gauge directions (L_xi g, xi.grad phibar) for xi = Xi(r) dr, Xi = the N1 nodal cardinal functions:
    (a, b, c, p) = ((sigma^2 V)' Xi/sigma^2, 2 V Xi' + V' Xi, 2 V Xi/r, V Xi phibar') (hairy note section 2.1)"""
    rn = M['rn']
    v = sd.at(rn)
    S, S1, V, V1, ph1 = v['sig'][0], v['sig'][1], v['V'][0], v['V'][1], v['ph'][1]
    return np.vstack([np.diag(V1 + 2 * S1 * V / S), 2 * np.diag(V) @ M['Du'] + np.diag(V1), np.diag(2 * V / rn),
                      np.diag(V * ph1)])


def m2(sd, lam, bE, C, N=40, coords=False):
    """M2: the explicit slice restricted to S n span{pure trace, p, gauge}. With coords=True also its Hessian Hy and
    norm Nd in the (t, p) nodal coordinates of tp_blocks (t, p at the N non-wall nodes)."""
    M = forms_b(sd, lam, bE, C, N)
    S = sla.null_space(M['L'])
    Wt = trace_p_vecs(N)
    W = np.hstack([Wt, gauge_vecs(sd, M)])
    Z = sla.null_space(np.hstack([S, -W]), rcond=1e-9)
    U, sv, _ = np.linalg.svd(S @ Z[:S.shape[1]], full_matrices=False)
    Q = U[:, :int(np.sum(sv > 1e-9 * sv[0]))]
    sym = lambda X: (X + X.T) / 2
    HQ, NQ = sym(Q.T @ M['hess'] @ Q), sym(Q.T @ M['norm'] @ Q)
    out = pencil(HQ, NQ)
    out['dim'] = Q.shape[1]
    if coords:
        y, *_ = np.linalg.lstsq(W, Q, rcond=None)
        N1 = N + 1
        out['wall'] = float(max(np.max(np.abs(y[0])), np.max(np.abs(y[N1]))))
        keep = [j for j in range(2 * N1) if j not in (0, N1)]
        Yi = np.linalg.inv(y[:2 * N1][keep])
        out['Hy'], out['Nd'] = sym(Yi.T @ HQ @ Yi), sym(Yi.T @ NQ @ Yi)
    return out


def full_excess(sd, lam, bE, C, N=40):
    R = HW.run(sd, lam, bE, C, N=N)
    return R['n_lms'] - sd.red, R


def low_pair(mus):
    pr = sorted([z for z in mus if z.imag > 1e-8], key=lambda z: z.real)
    return pr[0] if pr else None


# =============================================================================================== pool jobs

def job_full(args):
    """the engine's beta* (bisection, N = 40), its N = 56 bracket, and what the excess is made of just above it"""
    i, lam, C = args
    sd = SAD['super'][i]
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)
    bs, ex = first_onset(lambda b: full_excess(sd, lam, b, C, 40)[0], grid)
    out = dict(bs=bs, ex=ex)
    if bs is not None:
        out['b56'] = (full_excess(sd, lam, bs - 2e-3, C, 56)[0], full_excess(sd, lam, bs + 2e-3, C, 56)[0])
        e, R = full_excess(sd, lam, bs + 2e-3, C, 40)
        out['above'] = (e, R['n_negnorm'], R['n_cplx'], R['nW'])
        out['pair'] = low_pair([m['mu'] for m in R['phys'] if m['ns'] == 0])
    else:
        e, R = full_excess(sd, lam, 0.999 * edge(lam, C), C, 40)       # beyond the scan, next to the W2 edge
        out['at_edge'] = e
    return args, out


def job_m1(args):
    i, lam, C = args
    sd = SAD['super'][i]
    s = -0.25 - lam
    grid = np.linspace(0, 0.98 * edge(lam, C), 401)
    out = {}
    for N in (40, 56):
        B = tp_blocks_b(sd, N)
        f = lambda b: pencil(B['A'], Ntp(B, s, b, C))['excess']
        bs, ex = first_onset(f, grid, tol=1e-7)
        P0 = pencil(B['A'], Ntp(B, s, 0.5 * edge(lam, C), C))
        out[N] = dict(bs=bs, index=P0['index'], nN=P0['nN'], nA=inertia(B['A'])[0], Yres=B['Yres'])
        if bs is not None and N == 40:
            out['pair'] = low_pair(pencil(B['A'], Ntp(B, s, bs + 1e-5, C))['mu'])
    return args, out


def job_m2(args):
    sad, i, lam, C = args
    sd = SAD[sad][i]
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)
    bs, ex = first_onset(lambda b: m2(sd, lam, b, C, 40)['excess'], grid)
    P0 = m2(sd, lam, 0.0, C, 40)
    out = dict(bs=bs, index0=P0['index'], nN0=P0['nN'], dim=P0['dim'])
    if bs is not None:
        out['b56'] = (m2(sd, lam, bs - 2e-3, C, 56)['excess'], m2(sd, lam, bs + 2e-3, C, 56)['excess'])
        P = m2(sd, lam, bs + 2e-3, C, 40)
        out['index'] = P['index']
        out['pair'] = low_pair(P['mu'])
    return args, out


def job_full_new(args):
    """the engine's beta* on the metrics used to build nothing (LC_NEW)"""
    i, lam, C = args
    sd = SAD['super'][i]
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)
    bs, _ = first_onset(lambda b: full_excess(sd, lam, b, C, 40)[0], grid)
    return args, bs


def job_pairs(args):
    i, lam, C, b = args
    sd = SAD['super'][i]
    e, R = full_excess(sd, lam, b, C, 40)
    pf = sorted([m['mu'] for m in R['phys'] if m['ns'] == 0 and m['mu'].imag > 0], key=lambda z: z.real)[:3]
    P = m2(sd, lam, b, C, 40)
    pm = sorted([z for z in P['mu'] if z.imag > 1e-8], key=lambda z: z.real)[:3]
    return args, dict(full=pf, m2=pm, ef=e, em=P['excess'])


def zero_mode_norm(sd, lam, bE, C, N=40):
    """the Hessian zero mode of the slice pencil (the hair zero mode at the bifurcation): its |eigenvalue|, the gap to the
    next one, its slice norm, and the scalar mass int u^2 of its p component"""
    M = forms_b(sd, lam, bE, C, N)
    S = sla.null_space(M['L'])
    Hs, Ns = S.T @ M['hess'] @ S, S.T @ M['norm'] @ S
    w, V = np.linalg.eigh((Hs + Hs.T) / 2)
    k = int(np.argmin(np.abs(w)))
    z = V[:, k]
    N1 = N + 1
    e = np.zeros(4 * N1)
    e[3 * N1:] = (S @ z)[3 * N1:]
    Pu = float(e @ forms_b(sd, -0.25, 0.0, 1.0, N)['norm'] @ e)
    return dict(hz=float(abs(w[k])), gap=float(np.sort(np.abs(w))[1]), nz=float(z @ ((Ns + Ns.T) / 2) @ z), Pu=Pu)


def job_zero(args):
    lam, C = args
    sd = SAD['small_triv']
    r = [zero_mode_norm(sd, lam, b, C) for b in (0.0, 0.5, 1.0)]
    q = [x['nz'] / x['Pu'] for x in r]
    K1, K2 = (q[0] - q[1]) / 0.25, (q[0] - q[2]) / 1.0
    root = so.brentq(lambda b: zero_mode_norm(sd, lam, b, C)['nz'], 0.5 * math.sqrt(C / K2), 1.5 * math.sqrt(C / K2),
                     xtol=1e-10)
    z56 = zero_mode_norm(sd, lam, root, C, N=56)
    # M1's zero mode: the pure scalar (0, u) on pure trace + p; its M1 norm is C int u^2 whatever beta
    B = tp_blocks_b(sd, 40)
    w, V = np.linalg.eigh(B['A'])
    k = int(np.argmin(np.abs(w)))
    u = V[:, k]
    Nm = Ntp(B, -0.25 - lam, 1.0, C)
    m1n = float(u @ Nm @ u) / float(u[40:] @ B['P'] @ u[40:]) if np.linalg.norm(u[40:]) > 0.99 else None
    return args, dict(q0=q[0], K1=K1, K2=K2, root=root, n56=z56['nz'] / z56['Pu'], hz=max(x['hz'] for x in r),
                      gap=min(x['gap'] for x in r), m1n=m1n, m1t=float(np.linalg.norm(u[:40])))


def job_small(args):
    j, lam, C = args
    sd = SAD['small'][j]
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)
    bs, _ = first_onset(lambda b: full_excess(sd, lam, b, C, 40)[0], grid)
    out = dict(bs=bs)
    if bs is not None:
        out['b56'] = (full_excess(sd, lam, bs - 2e-3, C, 56)[0], full_excess(sd, lam, bs + 2e-3, C, 56)[0])
        out['pair'] = low_pair([m['mu'] for m in full_excess(sd, lam, bs + 2e-3, C, 40)[1]['phys'] if m['ns'] == 0])
    return args, out


def job_validate(args):
    i, lam, b, C = args
    sd = SAD['super'][i]
    out = {}
    for N in (40, 56):
        R = HW.run(sd, lam, b, C, N=N)
        Px = EB.slice_pencil(forms_b(sd, lam, b, C, N))
        a = np.array(sorted([m['mu'] for m in R['phys']], key=abs))
        dev = max(np.min(np.abs(Px['mu'] - z)) / max(1, abs(z)) for z in a[:30])
        out[N] = (R['n_lms'], Px['n'], Px['index'], Px['nN'], Px['dimS'], Px['nW'], dev, sd.red)
    return args, out


def job_structure(args):
    """M2 in (t, p) coordinates: Hessian against A, the dressing D = N_tp - N_d (positive semidefinite, rank N)"""
    i, lam, b, C = args
    sd = SAD['super'][i]
    out = {}
    for N in (40, 56):
        B = tp_blocks_b(sd, N)
        d = m2(sd, lam, b, C, N, coords=True)
        D = Ntp(B, -0.25 - lam, b, C) - d['Nd']
        eg = sla.eigh((D + D.T) / 2, sla.block_diag(B['T'], B['P']), eigvals_only=True)
        P1, P2 = pencil(d['Hy'], d['Nd']), pencil(B['A'], d['Nd'])
        p1, p2 = low_pair(P1['mu']), low_pair(P2['mu'])
        out[N] = dict(dim=d['dim'], wall=d['wall'], hdev=float(np.linalg.norm(d['Hy'] - B['A']) / np.linalg.norm(B['A'])),
                      dmin=float(eg.min()), dmax=float(eg.max()), rank=int(np.sum(eg > 1e-7 * eg.max())),
                      pdev=abs(p1 - p2) if (p1 is not None and p2 is not None) else 0.0, ex=(P1['excess'], P2['excess']))
    return args, out


def job_lens(_):
    """M2 at beta_E = 0 on EB's lens saddle (g4 = -3, phih = 1.3): corner slope C*(s)/s and the far end"""
    sd = SAD['sub'][0]
    B = tp_blocks_b(sd, 40)
    rho = EB.rho_star(B)

    def ex_m2(s, C):
        return pencil(B['A'], m2(sd, -0.25 - s, 0.0, C, 40, coords=True)['Nd'])['excess']

    def ex_full(s, C):
        return EB.excess(sd, s, C, 40)[0]

    def cstar(fn, s):
        a, b = 1e-9, 10 * s
        ea, eb = fn(s, a), fn(s, b)
        if ea == eb:
            return None
        for _ in range(30):
            m = math.sqrt(a * b)
            if fn(s, m) == ea:
                a = m
            else:
                b = m
        return math.sqrt(a * b) / s
    corner = {s: (cstar(ex_m2, s), cstar(ex_full, s)) for s in (2e-4, 5e-4)}
    far = {s: (ex_m2(s, 1e-6), ex_full(s, 1e-6)) for s in (0.02, 0.04, 0.07, 0.1, 0.2, 0.4, 0.6)}
    return dict(rho=rho, corner=corner, far=far, red=sd.red)


def m2_variant(sd, lam, b, C, var):
    """partial-dressing variants of M2 = (A, N_tp - D), D = B G^-1 B^T: 'M2'; 'noAtp' (A_tp = 0); 'Bt0' (only the
    scalar is dressed: D_tt = D_tp = 0); 'Bp0' (only the trace is dressed: D_pp = D_tp = 0); 'M1' (D = 0)"""
    key = (round(b, 12),)
    cache = SAD.setdefault('_cache', {})
    ck = (sd.idx, lam, C) + key
    if ck not in cache:
        if len(cache) > 400:
            cache.clear()
        cache[ck] = m2(sd, lam, b, C, 40, coords=True)['Nd']
    Nd = cache[ck]
    B = SAD['_B'][sd.idx]
    N = B['N']
    N1n = Ntp(B, -0.25 - lam, b, C)
    D = N1n - Nd
    it, ip = np.arange(N), np.arange(N, 2 * N)
    A = B['A'].copy()
    Dm = D.copy()
    if var == 'noAtp':
        A[np.ix_(it, ip)] = 0.0
        A[np.ix_(ip, it)] = 0.0
    elif var == 'Bt0':
        Dm[np.ix_(it, it)] = 0.0
        Dm[np.ix_(it, ip)] = 0.0
        Dm[np.ix_(ip, it)] = 0.0
    elif var == 'Bp0':
        Dm[np.ix_(ip, ip)] = 0.0
        Dm[np.ix_(it, ip)] = 0.0
        Dm[np.ix_(ip, it)] = 0.0
    elif var == 'M1':
        Dm[:] = 0.0
    return pencil(A, N1n - Dm)['excess']


VARIANTS = ['M2', 'noAtp', 'Bt0', 'Bp0']


def job_variants(args):
    i, lam, C = args
    sd = SAD['super'][i]
    SAD.setdefault('_B', {})[sd.idx] = tp_blocks_b(sd, 40)
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)
    out = {}
    for var in VARIANTS:
        out[var] = first_onset(lambda b: m2_variant(sd, lam, b, C, var), grid, tol=5e-4)[0]
    return args, out


TH = [(1.0, 1.0), (0.0, 1.0), (0.5, 1.0), (1.5, 1.0), (1.0, 0.0), (1.0, 0.5), (1.0, 1.5)]


def job_switch(args):
    i, lam, C, thTL, tht = args
    sd = SAD['super'][i]
    grid = np.linspace(0, 0.98 * edge(lam, C), 41)

    def f(b):
        P = EB.slice_pencil(forms_b(sd, lam, b, C, 40), th_TL=thTL, th_t=tht)
        return P['n'] - P['index']
    bs, ex = first_onset(f, grid, tol=5e-4)
    P0 = EB.slice_pencil(forms_b(sd, lam, 0.0, C, 40), th_TL=thTL, th_t=tht)
    return args, dict(bs=bs, index0=P0['index'], red=sd.red)


# =============================================================================================== A: exact structure

def run_A():
    section("A", "Exact structure: the (t, p) norm with beta_E != 0, and the slice norm of a scalar wave")
    # A1 the pointwise (t, p) norm
    t_, y1, y2, p_, lam_, C_, b_ = sp.symbols('t y1 y2 p lam C beta')
    a, b, c = t_ / 4 + y1, t_ / 4 + y2, t_ / 4 - (y1 + y2) / 2
    Nd = sp.expand(a ** 2 + b ** 2 + 2 * c ** 2 + lam_ * (a + b + 2 * c) ** 2 + 2 * b_ * p_ * (a + b + 2 * c) + C_ * p_ ** 2)
    P_ = sp.Poly(Nd, t_, y1, y2, p_)
    s_ = -(1 + 4 * lam_) / 4
    ok = sp.simplify(P_.coeff_monomial(t_ ** 2) + s_) == 0 and sp.simplify(P_.coeff_monomial(t_ * p_) - 2 * b_) == 0 \
        and sp.simplify(P_.coeff_monomial(p_ ** 2) - C_) == 0 \
        and all(sp.simplify(P_.coeff_monomial(m)) == 0 for m in (t_ * y1, t_ * y2, y1 * p_, y2 * p_))
    det = sp.Matrix([[-s_, b_], [b_, C_]]).det()
    ok &= sp.simplify(det + (s_ * C_ + b_ ** 2)) == 0
    report("A1 with h = t g/n + h^TL the norm of G_lam + 2 beta_E p tr h + C p^2 is |h^TL|^2 + (t, p) [[-s, beta_E], "
           "[beta_E, C]] (t, p)^T: the traceless part stays block-diagonal and beta_E couples only trace and scalar. "
           "det = -(s C + beta_E^2) < 0 for s, C > 0, so the (t, p) norm has exactly one negative direction per point, "
           "whatever beta_E: there is no corner in which trace and scalar become null together, and no C -> 0 limit in which "
           "the scalar tower leaves [symbolic]", ok, f"det = {sp.factor(det)}")
    # A2 the slice norm of a scalar wave
    k, psi, pp = sp.symbols('k psi p', positive=True)
    h2, tt = 4 * k ** 4 * psi ** 2, -2 * k ** 2 * psi               # h = L_xi g for xi_a = i k_a psi (longitudinal)
    sol = sp.solve(sp.Eq(-2 * k ** 2 * psi * (1 + lam_) + b_ * pp, 0), psi)[0]   # k^a h_ab + k_b (lam t + beta p) = 0
    Nw = sp.simplify((h2 + lam_ * tt ** 2 + 2 * b_ * pp * tt + C_ * pp ** 2).subs(psi, sol))
    ok = sp.simplify(Nw - (C_ - b_ ** 2 / (1 + lam_)) * pp ** 2) == 0
    report("A2 the slice norm of a scalar wave on flat R^n: a pure scalar wave p is not in the slice when beta_E != 0 "
           "(P^dag v contains -2 beta_E grad p); its slice representative carries the longitudinal metric part h = L_xi g "
           "fixed by k^a h_ab + k_b(lam t + beta_E p) = 0, and its norm is (C - beta_E^2/(1+lam)) p^2. So the hairy note's "
           "line (1+lam)C = beta_E^2 is where a short scalar wave's physical norm vanishes; the gauge dressing of the "
           "scalar norm is the new ingredient of beta_E != 0 [symbolic]", ok, f"norm = {sp.factor(Nw)}")


# =============================================================================================== B: the engine's threshold

def run_B(P, S):
    section("B", "The engine's threshold beta*(saddle), bisected")
    t0 = time.time()
    jobs = [(i, lam, C) for (lam, C) in LC for i in range(len(S['super']))]
    FU = dict(P.map(job_full, jobs, chunksize=1))
    ok, okg, rows = True, True, []
    for (lam, C) in LC:
        e = edge(lam, C)
        g15 = np.linspace(0, 0.98 * e, 15)
        thr = []
        for i, sd in enumerate(S['super']):
            r = FU[(i, lam, C)]
            thr.append(r['bs'])
            if r['bs'] is not None:
                ok &= r['b56'] == (0, 2) and r['above'] == (2, 0, 2, 0) and r['pair'] is not None \
                    and abs(r['pair'].real) < 0.03 and abs(r['pair'].imag) > 0.1
                ok &= all(x == 0 for x, b in zip(r['ex'], np.linspace(0, 0.98 * e, 41)) if b < r['bs'])
                grid_first = float(min(b for b in g15 if b >= r['bs']))
            else:
                ok &= all(x == 0 for x in r['ex'])
                grid_first = None
            want = E3_LOG[(lam, C)][i]
            okg &= (grid_first is None and want is None) or (grid_first is not None and want is not None and
                                                              abs(grid_first - want) < 0.0051)
        rows.append(f"lam={lam} C={C} (W2 edge {e:.4f}, (1+lam)C line {math.sqrt((1 + lam) * C):.4f}): beta* = "
                    + ", ".join(fmt(x) for x in thr))
    report("B1 the engine's threshold, bisected to 2e-4 on the 12 supercritical saddles for the four metrics of the hairy "
           "note's E3: N = 56 confirms each bracket (excess 0 at beta* - 0.002, 2 at beta* + 0.002); just above beta* the "
           "excess is one complex pair with Re mu -> 0- (n_cplx 2, n_negnorm 0, n_W 0) and |Im mu| > 0.1, and below it there "
           "is no excess on the scan; every refined value lies in the grid cell that E3 reported (the first E3 grid point "
           "above beta* is E3's threshold) [numerical]", ok and okg,
           f"brackets/composition {ok}, E3 cells {okg}; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # B2 the shape along the branch
    sup = S['super']
    shape = {}
    for (lam, C) in LC[:3]:
        thr = [FU[(i, lam, C)]['bs'] for i in range(len(sup))]
        pf = [FU[(i, lam, C)].get('pair') for i in range(len(sup))]
        shape[(lam, C)] = (thr, pf)
    t5, _ = shape[(-0.5, 1.0)]
    t3, _ = shape[(-0.3, 1.0)]
    t7, _ = shape[(-0.75, 1.0)]
    i3 = 9                                                          # r+ = 0.3
    okf = all(np.diff(t5[:i3 + 1]) < 0) and t5[-1] > t5[i3] and min(t5) == t5[i3] \
        and all(np.diff([x for x in t3[:i3 + 1] if x is not None]) < 0) and t3[-1] > t3[i3] \
        and all(np.diff(t7[:7]) < 0) and t7[-1] == min(t7)
    fr = [abs(p.imag) for p in shape[(-0.5, 1.0)][1]]
    okf &= fr[0] < 0.3 and all(np.diff(fr[:9]) > 0)
    report("B2 the shape: beta* falls along the branch from the bifurcation to r+ = 0.3 (phih = 1.36) for lam = -1/2 and "
           "-0.3, then rises slightly to r+ = 0.1, so 'only falls' (E3, at its grid step of 0.07-0.12) holds up to a shallow "
           "minimum at r+ = 0.3; for lam = -3/4 it falls to a plateau (0.539 +- 0.0003 for phih = 1.1-1.3) and then on to "
           "its smallest value at r+ = 0.1. The crossing "
           "frequency |Im mu| grows from ~0.2 at phih = 0.1 to ~3.7: the crossing pair is born at mu = 0 (section D) "
           "[numerical]", okf,
           "lam=-0.5: min " + fmt(min(t5)) + f" at r+ = 0.3, {fmt(t5[-1])} at r+ = 0.1; lam=-0.3: min {fmt(t3[i3])}, "
           f"{fmt(t3[-1])} at r+ = 0.1; |Im mu| at beta* (lam=-0.5): " + ", ".join(f"{x:.3f}" for x in fr))
    return FU


# =============================================================================================== C: the pure-trace pencil

def run_C(P, S, FU):
    section("C", "The pure-trace (t, p) pencil M1 = (A, N_tp(s, beta_E, C)): the brief's model")
    t0 = time.time()
    jobs = [(i, lam, C) for (lam, C) in LC for i in range(len(S['super']))]
    M1 = dict(P.map(job_m1, jobs, chunksize=2))
    sup = S['super']
    ok_idx = all(M1[k][N]['index'] == 0 and M1[k][N]['nN'] == M1[k][N]['nA'] == N for k in jobs for N in (40, 56))
    ok_conv = all((M1[k][40]['bs'] is None) == (M1[k][56]['bs'] is None) and
                  (M1[k][40]['bs'] is None or abs(M1[k][40]['bs'] - M1[k][56]['bs']) < 1e-4) for k in jobs)
    ok_X = max(M1[k][40]['Yres'] for k in jobs) < 1e-12
    miss = [k for k in jobs if FU[k]['bs'] is not None and M1[k][40]['bs'] is None]
    ratios = [M1[k][40]['bs'] / FU[k]['bs'] for k in jobs if FU[k]['bs'] is not None and M1[k][40]['bs'] is not None]
    small_miss = all(M1[(i, lam, C)][40]['bs'] is None for (lam, C) in LC for i in (0, 1))
    ok = ok_idx and ok_conv and ok_X and len(miss) > 0 and small_miss and min(ratios) > 1.1
    rows = []
    for (lam, C) in LC:
        rows.append(f"lam={lam} C={C}: M1 beta* = " + ", ".join(fmt(M1[(i, lam, C)][40]['bs']) for i in range(len(sup)))
                    + "; M1/engine = " + ", ".join('-' if (M1[(i, lam, C)][40]['bs'] is None or FU[(i, lam, C)]['bs'] is None)
                                                   else f"{M1[(i, lam, C)][40]['bs'] / FU[(i, lam, C)]['bs']:.2f}"
                                                   for i in range(len(sup))))
    report("C1 the brief's model fails. M1's mode index is 0 at every point (n_-(A) = n_-(N_tp) = N, A1), so its excess is "
           "its count. Its first imaginary-axis crossing is N-converged (N = 40 and 56 agree to 1e-4) but it is not "
           "beta*: it misses the threshold altogether at small hair (no crossing at phih = 0.1, 0.3 for any metric, where "
           "the engine fails from 1.06 and 0.83 on), and where it exists it lies 12-100% above the engine's (ratios "
           "below), i.e. it is non-conservative [numerical]", ok,
           f"engine thresholds M1 misses: {len(miss)}; M1/engine ratio {min(ratios):.2f} ... {max(ratios):.2f}; "
           f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # C2 M1 sees the same pair, more weakly coupled
    fr = {k: (M1[k]['pair'], FU[k]['pair']) for k in jobs if 'pair' in M1[k] and FU[k]['bs'] is not None}
    dev = {k: abs(abs(a.imag) / abs(b.imag) - 1) for k, (a, b) in fr.items()}
    d_lam = {lc: max(v for k, v in dev.items() if (k[1], k[2]) == lc) for lc in LC[:3]}
    report("C2 where M1 crosses, it crosses with the engine's pair: its crossing frequency matches the engine's (each at "
           "its own threshold) within 7% for lam = -1/2 and -0.3 and within 30% for lam = -3/4, where its threshold is "
           "furthest off; the engine's next pair has |Im mu| > 10 (E4), so the identification is unambiguous. M1 couples "
           "the right pair too weakly; what it lacks is the gauge dressing of the (t, p) norm (sections D, E) [numerical]",
           d_lam[(-0.5, 1.0)] < 0.07 and d_lam[(-0.3, 1.0)] < 0.07 and d_lam[(-0.75, 1.0)] < 0.30,
           f"{len(fr)} saddle-metric pairs; max relative frequency difference by lam: "
           + ", ".join(f"{lc[0]}: {v:.3f}" for lc, v in d_lam.items()))
    return M1


# =============================================================================================== D: the bifurcation

def run_D(P, S, FU, M1):
    section("D", "The bifurcation end: the hair zero mode's slice norm C int u^2 - beta_E^2 K(lam)")
    t0 = time.time()
    keys = [(lam, 1.0) for lam in LAMS_K] + [(-0.5, 4.0), (-0.5, 0.25)]
    ZR = dict(P.map(job_zero, keys))
    ok = all(abs(ZR[k]['q0'] - k[1]) < 1e-8 and abs(ZR[k]['K1'] / ZR[k]['K2'] - 1) < 1e-6 and abs(ZR[k]['n56']) < 1e-8
             and ZR[k]['hz'] < 1e-10 and ZR[k]['gap'] > 1e-3 for k in keys)
    Kl = {lam: ZR[(lam, 1.0)]['K2'] for lam in LAMS_K}
    ok &= all(abs(ZR[(-0.5, C)]['K2'] / Kl[-0.5] - 1) < 1e-6 for C in (4.0, 0.25))
    ok &= all(abs(ZR[(-0.5, C)]['root'] / math.sqrt(C / Kl[-0.5]) - 1) < 1e-6 for C in (1.0, 4.0, 0.25))
    ok &= all(Kl[lam] < 1 / (1 + lam) for lam in LAMS_K) and all(np.diff([Kl[lam] for lam in LAMS_K]) > 0)
    ok &= all(ZR[k]['m1n'] is not None and abs(ZR[k]['m1n'] - k[1]) < 1e-8 for k in keys)
    inv = [1 / Kl[lam] for lam in LAMS_K]
    slopes = np.diff(inv) / np.diff(LAMS_K)
    report("D1 on Schwarzschild-AdS at the bifurcation r_b the hair zero mode u (the Dirichlet scalar mode with "
           "-box u = 10 u) is a zero mode of every metric. Its slice representative is (L_xi g, u) with xi fixed by the slice "
           "condition, and its slice norm is exactly C int u^2 - beta_E^2 K(lam) (K from beta_E = 0.5 and 1 agree to 1e-6; "
           "K does not depend on C), K(lam) = sup_xi (int u tr L_xi g)^2 / (int u^2 G_lam(xi)) being the gauge-block Rayleigh "
           "quotient of u. It vanishes at beta0 = sqrt(C/K(lam)) (N = 56: |norm| < 1e-8 there). K < 1/(1+lam), the "
           "flat-space value of A2, so beta0 > sqrt((1+lam)C). M1 has no such dressing: there the zero mode is the pure "
           "scalar (0, u), with norm C int u^2 for every beta_E [numerical]", ok,
           "K(lam) = " + ", ".join(f"{lam}: {Kl[lam]:.6f}" for lam in LAMS_K) + "; beta0(C=1) = "
           + ", ".join(f"{math.sqrt(1 / Kl[lam]):.4f}" for lam in LAMS_K) + "; d(1/K)/dlam = "
           + ", ".join(f"{x:.3f}" for x in slopes) + f"; {time.time() - t0:.0f} s")
    # D2 the engine's threshold approaches beta0
    t0 = time.time()
    jobs = [(j, lam, C) for (lam, C) in LC[:3] for j in range(2)]
    SM = dict(P.map(job_small, jobs, chunksize=1))
    rows, ok = [], True
    for (lam, C) in LC[:3]:
        b0 = math.sqrt(C / Kl[lam])
        e = edge(lam, C)
        th = [SM[(0, lam, C)]['bs'], SM[(1, lam, C)]['bs'], FU[(0, lam, C)]['bs']]
        if b0 > e:
            ok &= all(x is None for x in th)
            rows.append(f"lam={lam} C={C}: beta0 = {b0:.4f} > W2 edge {e:.4f}: no threshold at phih = 0.02, 0.05, 0.1 "
                        f"(engine: {th})")
            continue
        ph = [S['small'][0].phih, S['small'][1].phih]
        ext = th[0] - (th[1] - th[0]) * ph[0] / (ph[1] - ph[0])
        frq = [abs(SM[(j, lam, C)]['pair'].imag) for j in range(2)]
        ok &= abs(ext / b0 - 1) < 3e-3 and all(SM[(j, lam, C)]['b56'] == (0, 2) for j in range(2)) and th[0] < b0 \
            and th[0] > th[1] > th[2] and 0.6 < (frq[1] / frq[0]) / (ph[1] / ph[0]) < 1.4
        rows.append(f"lam={lam} C={C}: beta0 = {b0:.5f}; engine beta* = {th[0]:.4f}, {th[1]:.4f}, {th[2]:.4f} at phih = "
                    f"0.02, 0.05, 0.1; linear extrapolation to phih = 0: {ext:.5f} ({ext / b0 - 1:+.2%}); crossing "
                    f"|Im mu| = {frq[0]:.4f}, {frq[1]:.4f}")
    b04 = math.sqrt(4.0 / Kl[-0.5])
    ok &= b04 > edge(-0.5, 4.0) and all(FU[(i, -0.5, 4.0)]['bs'] is None for i in range(5))
    report("D2 the bifurcation end of the threshold is beta0: on two new saddles near the bifurcation (phih = 0.02, 0.05; "
           "N = 56 brackets) and at phih = 0.1 the engine's beta* rises toward beta0, a linear extrapolation to phih = 0 "
           "hits it to 0.3%, and the crossing frequency vanishes like phih: the crossing pair is the hair zero mode's "
           "Jordan pair, which forms at beta0 when the zero mode's norm vanishes. For (lam, C) = (-0.3, 1) and (-1/2, 4) "
           "beta0 lies beyond the W2 edge (1.35 > 0.95, 2.37 > 1.73), which is why the engine finds no threshold near the "
           "bifurcation there [numerical]", ok, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D3 the hairy note's per-level threshold at the bifurcation is the per-level version of beta0
    sd = S['super'][0]
    lv = HW.scalar_levels(sd)
    L1, k1, nu1 = lv[0]['L'], lv[0]['kap'], lv[0]['nu']
    ok, rows = True, []
    for (lam, C) in LC:
        e = edge(lam, C)
        s = -0.25 - lam
        grid = np.linspace(0, 0.98 * e, 99)                          # E3's per-level scan
        pl = next((b for b in grid if HW.per_level_pred(lv, lam, b, C, 1.0) > 0), None)
        bJ = math.sqrt(C * (1 + lam - k1 / L1) + n * s * nu1 / L1)   # sum of the level-1 roots changes sign
        Kpl = 1 / (1 + lam - k1 / L1)
        b0 = math.sqrt(C / Kl[lam]) if lam in Kl else None
        if bJ < 0.98 * e:
            ok &= pl is not None and abs(pl - bJ) <= grid[1] + 1e-12 and Kpl > Kl[lam] and pl < b0
        else:
            ok &= pl is None
        rows.append(f"lam={lam} C={C}: per-level scan {fmt(pl, 3)}; level-1 sign change sqrt(C(1+lam-kappa1/L1) + n s nu1/L1) "
                    f"= {bJ:.4f}; per-level dressing 1/(1+lam-kappa1/L1) = {Kpl:.4f} against K(lam) = {Kl[lam]:.4f}; "
                    f"beta0 = {b0:.4f}; W2 edge {e:.4f}")
    report("D3 the hairy note's per-level threshold near the bifurcation (E3: 0.91 at lam = -1/2, 0.75 at -3/4, none at "
           "lam = -0.3 and at C = 4) is the same zero-mode condition in the IR note's per-level pencil: at the hair level "
           "(L1, kappa1, nu1 of phih = 0.1) the two roots change sign together at beta^2 = C(1 + lam - kappa1/L1) + "
           "n s nu1/L1, and for nu1 -> 0 that is a double zero, beta^2 = C/K_pl with K_pl = 1/(1 + lam - kappa1/L1). "
           "K_pl exceeds the cavity's K(lam), so the per-level model over-dresses the hair mode and its bifurcation "
           "threshold lies below beta0: conservative there, as E3 found [numerical]", ok,
           f"phih = 0.1 hair level: L1 = {L1:.4f}, kappa1 = {k1:.4f}, nu1 = {nu1:.5f}")
    for x in rows:
        note(x)
    return Kl


# =============================================================================================== E: the physical (t, p) system

def run_E(P, S, FU, M1, Kl):
    section("E", "M2, the (t, p) system on the physical slice: A with the gauge-dressed norm N_tp - D")
    t0 = time.time()
    sup = S['super']
    pts = [(0, -0.5, 1.05, 1.0), (0, -0.5, 1.15, 1.0), (5, -0.5, 0.55, 1.0), (5, -0.5, 0.65, 1.0), (11, -0.75, 0.6, 1.0),
           (8, -0.3, 0.7, 1.0), (10, -0.5, 1.6, 4.0), (3, -0.5, 0.3, 0.2)]
    VA = dict(P.map(job_validate, pts, chunksize=1))
    ok = all(VA[k][N][0] == VA[k][N][1] and VA[k][N][2] == VA[k][N][7] and VA[k][N][3] == N and VA[k][N][4] == 3 * N
             and VA[k][N][5] == 0 and VA[k][N][6] < 1e-7 for k in pts for N in (40, 56))
    report("E1 the explicit slice reproduces the w-penalty engine at beta_E != 0 (EB's C1 did beta_E = 0 only): same LMS "
           "count, lowest 30 eigenvalues to 1e-7, n_-(N|S) = N, mode index = canonical count, at 8 points with N = 40 and "
           "56 [numerical]", ok, "max deviation " + f"{max(VA[k][N][6] for k in pts for N in (40, 56)):.1e}")
    st = [(5, -0.5, 0.6, 1.0), (2, -0.5, 0.75, 1.0), (9, -0.75, 0.55, 1.0), (0, -0.5, 1.05, 1.0)]
    SR = dict(P.map(job_structure, st, chunksize=1))
    ok = all(SR[k][N]['dim'] == 2 * N and SR[k][N]['wall'] < 1e-9 and SR[k][N]['hdev'] < 1e-3 and SR[k][N]['rank'] == N
             and SR[k][N]['dmin'] > -1e-3 * SR[k][N]['dmax'] and SR[k][N]['pdev'] < 1e-3 and
             SR[k][N]['ex'][0] == SR[k][N]['ex'][1] for k in st for N in (40, 56))
    ok &= all(abs(SR[k][56]['dmin']) < abs(SR[k][40]['dmin']) for k in st)
    report("E2 M2's construction: S n span{pure trace, p, L_xi g} has dimension 2N, contains no wall values of t and p, "
           "and in the (t, p) coordinates of tp_blocks its Hessian is A (relative difference < 1e-3, the discretisation of "
           "the gauge directions), so (Hy, N_d) and (A, N_d) have the same unstable eigenvalues and excess. The dressing "
           "D = N_tp - N_d is positive semidefinite of rank N (its negative eigenvalues, < 1e-3 relative, shrink with N), "
           "as the Schur complement B G^-1 B^T over a positive gauge block must be. M1 is M2 with D = 0 [numerical]", ok,
           "; ".join(f"phih={sup[k[0]].phih:.2f} lam={k[1]} b={k[2]}: |Hy-A|/|A| = {SR[k][40]['hdev']:.1e}, D in "
                     f"[{SR[k][40]['dmin']:.1e}, {SR[k][40]['dmax']:.2f}] (N = 56: {SR[k][56]['dmin']:.1e})" for k in st))
    # E3 thresholds
    jobs = [('super', i, lam, C) for (lam, C) in LC + LC_NEW for i in range(len(sup))]
    M2R = dict(P.map(job_m2, jobs, chunksize=1))
    FN = dict(P.map(job_full_new, [(i, lam, C) for (lam, C) in LC_NEW for i in range(len(sup))], chunksize=1))
    eng = lambda i, lam, C: FU[(i, lam, C)]['bs'] if (lam, C) in LC else FN[(i, lam, C)]
    rows, rel, ok = [], {}, True
    for (lam, C) in LC + LC_NEW:
        r_ = []
        for i in range(len(sup)):
            m, f = M2R[('super', i, lam, C)], eng(i, lam, C)
            ok &= m['index0'] == 0 and m['nN0'] == 40 and m['dim'] == 80
            if m['bs'] is not None:
                ok &= m['b56'] == (0, 2) and m['index'] == 0
            if f is not None:
                ok &= m['bs'] is not None and m['bs'] <= f + 3e-3
                r_.append(m['bs'] / f - 1)
                rel[(i, lam, C)] = m['bs'] / f - 1
            elif m['bs'] is not None:
                ok &= (lam, C) == (-0.5, 4.0) and m['bs'] > 0.95 * edge(lam, C)
        rows.append(f"lam={lam} C={C}{' (new)' if (lam, C) in LC_NEW else ''}: engine " +
                    ", ".join(fmt(eng(i, lam, C)) for i in range(len(sup))) + "; M2 " +
                    ", ".join(fmt(M2R[('super', i, lam, C)]['bs']) for i in range(len(sup))))
    worst = min(rel.values())
    ends = [rel[k] for k in rel if k[0] == 0 or k[0] >= 9]
    ok &= worst > -0.12 and max(abs(x) for x in ends) < 0.04
    old = [v for k, v in rel.items() if (k[1], k[2]) in LC]
    new = [v for k, v in rel.items() if (k[1], k[2]) in LC_NEW]
    report("E3 M2 predicts beta*: on the 12 saddles x 4 metrics of E3 and on 3 metrics used to build nothing "
           "((-0.4, 1), (-0.6, 1), (-1/2, 1/4)), M2's first crossing is never more than 0.3% above the engine's (that at the "
           "two deepest lam = -3/4 saddles; elsewhere it is below) and at most 11% below it; at the bifurcation "
           "end (phih = 0.1) and deep in the branch (r+ <= 0.3) it is within 4%. Where the engine has no threshold before "
           "0.98 x the W2 edge, M2 has none either, except (-1/2, 4) at phih = 1.0-1.3 where M2 finds one at 0.96-0.97 x the "
           "edge. M2's mode index is 0 and n_-(N_d) = N everywhere (the thermodynamic negative mode lives in the York TT "
           "part); N = 56 confirms every bracket [numerical]", ok,
           f"M2/engine - 1: old metrics {min(old):+.1%} ... {max(old):+.1%}, new {min(new):+.1%} ... {max(new):+.1%}; "
           f"at phih = 0.1 and r+ <= 0.3: max |.| {max(abs(x) for x in ends):.1%}; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    note("(-1/2, 4) beyond the scan: engine excess at 0.999 x the W2 edge = "
         + ", ".join(str(FU[(i, -0.5, 4.0)].get('at_edge', '-')) for i in range(len(sup))))
    # E4 the same pair
    pj = []
    for i in (2, 5, 9):
        bs = FU[(i, -0.5, 1.0)]['bs']
        for f in (0.9, 1.0, 1.1):
            pj.append((i, -0.5, 1.0, round(f * bs, 6)))
    PR = dict(P.map(job_pairs, pj, chunksize=1))
    ok, rows = True, []
    for k in pj:
        v = PR[k]
        d1 = abs(v['full'][0] - v['m2'][0])
        d23 = max(abs(a - b) / abs(a) for a, b in zip(v['full'][1:3], v['m2'][1:3]))
        ok &= d1 < 0.35 and d23 < 0.01 and v['m2'][0].real < v['full'][0].real + 1e-3
        rows.append(f"{lab(sup[k[0]])} beta = {k[3]:.4f}: engine {v['full'][0]:.4f} (excess {v['ef']}), M2 {v['m2'][0]:.4f} "
                    f"(excess {v['em']}); next two pairs agree to {d23:.1e}")
    report("E4 it is the same pair: at beta = 0.9, 1.0, 1.1 x beta* (phih = 0.5, 1.0, r+ = 0.3; lam = -1/2, C = 1) the "
           "lowest complex pair of M2 lies within 0.35 of the engine's and to its left (hence M2's lower threshold), and "
           "the next two pairs agree to 1%: M2 is the (t, p) part of the engine's spectrum [numerical]", ok)
    for x in rows:
        note(x)
    # E5 beta_E = 0 on the lens saddle
    LZ = P.apply_async(job_lens, (0,)).get()
    c_ok = all(a is not None and b is not None and abs(a / LZ['rho'] - 1) < 2e-3 for a, b in LZ['corner'].values())
    far_ok = all(a == 2 for a, b in LZ['far'].values()) and all(b == 0 for s, (a, b) in LZ['far'].items() if s >= 0.07) \
        and all(b == 2 for s, (a, b) in LZ['far'].items() if s <= 0.04)
    report("E5 at beta_E = 0 (EB's lens saddle, g4 = -3, phih = 1.3) M2 has the engine's corner slope rho* = 1.0119 (its "
           "C*(s)/s at s = 2e-4, 5e-4 within 0.2%: in the corner D is second order, so M2 = M1 = EB's corner pencil), but its "
           "lens does not close: at C = 1e-6 M2 over-counts by 2 up to s = 0.6, while the engine stops at s* = 0.0567. The "
           "York TT part, which M2 drops, is what closes the beta_E = 0 lens (EB's F1), whereas for the beta_E threshold it "
           "is a correction of at most 11% [numerical]", c_ok and far_ok,
           f"rho*(tp) = {LZ['rho']:.5f}; C*/s (M2, engine): " + "; ".join(f"s={s}: {a:.5f}, {b:.5f}" for s, (a, b) in
                                                                          LZ['corner'].items())
           + "; excess at C = 1e-6 (M2, engine): " + ", ".join(f"s={s}: {a}, {b}" for s, (a, b) in LZ['far'].items()))
    return M2R


# =============================================================================================== F: coupling switches

def run_F(P, S, FU, M2R, Kl):
    section("F", "Which coupling sets beta*: partial dressings of M2 and the explicit-slice switches")
    t0 = time.time()
    sup = S['super']
    jobs = [(i, lam, C) for (lam, C) in LC[:3] for i in range(len(sup))]
    VR = dict(P.map(job_variants, jobs, chunksize=1))
    rows, ok = [], True
    for (lam, C) in LC[:3]:
        b0 = math.sqrt(C / Kl[lam])
        e = edge(lam, C)
        m2v = [VR[(i, lam, C)]['M2'] for i in range(len(sup))]
        ok &= all(abs(a - M2R[('super', i, lam, C)]['bs']) < 2e-3 if (a is not None) else
                  M2R[('super', i, lam, C)]['bs'] is None for i, a in enumerate(m2v))
        na = [VR[(i, lam, C)]['noAtp'] for i in range(len(sup))]
        bp = [VR[(i, lam, C)]['Bp0'] for i in range(len(sup))]
        # no hair coupling: only the bifurcation end survives, and it does not fall
        ok &= (na[0] is None if b0 > e else abs(na[0] / b0 - 1) < 0.02)
        ok &= all(x is None or x > 0.95 * (na[0] if na[0] else b0) for x in na[1:])
        # trace dressing only: no threshold at small hair (the zero mode is undressed)
        ok &= bp[0] is None and bp[1] is None
        rows.append(f"lam={lam} C={C} (beta0 {b0:.4f}): " + "; ".join(
            f"{v} " + ", ".join(fmt(VR[(i, lam, C)][v], 3) for i in range(len(sup))) for v in VARIANTS)
            + "; engine " + ", ".join(fmt(FU[(i, lam, C)]['bs'], 3) for i in range(len(sup))))
    bt = {(i, lam, C): VR[(i, lam, C)]['Bt0'] for (i, lam, C) in jobs}
    dev_bt = {lc: max(abs(bt[(i,) + lc] / FU[(i,) + lc]['bs'] - 1) for i in range(len(sup))
                      if bt[(i,) + lc] is not None and FU[(i,) + lc]['bs'] is not None) for lc in LC[:3]}
    ok &= dev_bt[(-0.5, 1.0)] < 0.12 and dev_bt[(-0.75, 1.0)] > 0.12
    report("F1 partial dressings of M2 (D = B G^-1 B^T with the trace rows B_t or the scalar rows B_p of B removed, so each "
           "variant is again a Schur complement) and the hair coupling: (i) A_tp = 0: only the bifurcation end survives "
           "(beta0 within 2% at phih = 0.1, or nothing when beta0 lies beyond the edge) and it does not fall along the "
           "branch: the trace-scalar hair coupling A_tp (proportional to phibar' and V'(phibar)) drives the fall. (ii) Only "
           "the trace dressed (B_p = 0): no threshold at phih = 0.1, 0.3: the scalar's dressing carries the bifurcation end. "
           "(iii) Only the scalar dressed (B_t = 0): within 12% of the engine at lam = -1/2, but off by more at "
           "lam = -3/4 (s = 1/2), where the trace's dressing -s int t tr L_xi g matters: the full dressing is needed "
           "quantitatively [numerical]", ok,
           "scalar-only dressing vs engine, max |rel|: " + ", ".join(f"{lc}: {v:.1%}" for lc, v in dev_bt.items())
           + f"; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # F2 the explicit-slice switches
    t0 = time.time()
    picks = [1, 3, 5, 9]
    sj = [(i, lam, C, a, b) for (lam, C) in [(-0.5, 1.0), (-0.75, 1.0)] for i in picks for (a, b) in TH]
    SW = dict(P.map(job_switch, sj, chunksize=1))
    ok, rows = True, []
    for (lam, C) in [(-0.5, 1.0), (-0.75, 1.0)]:
        for i in picks:
            g = lambda a, b: SW[(i, lam, C, a, b)]
            base = g(1.0, 1.0)['bs']
            ok &= abs(base - FU[(i, lam, C)]['bs']) < 2e-3
            ok &= all(g(a, b)['index0'] == sup[i].red for (a, b) in TH if (a, b) != (1.5, 1.0))
            ok &= g(0.0, 1.0)['bs'] < g(0.5, 1.0)['bs'] < base
            ok &= g(1.0, 1.5)['bs'] < base
            ok &= g(1.0, 0.0)['bs'] is None
            if lam == -0.5:
                ok &= g(1.0, 0.5)['bs'] is None
            rows.append(f"lam={lam} {lab(sup[i])}: beta* = " + ", ".join(
                f"(th_TL {a}, th_t {b}) {fmt(g(a, b)['bs'])}" + ('' if g(a, b)['index0'] == sup[i].red else
                                                                  f" [index {g(a, b)['index0']} != {sup[i].red}]")
                for (a, b) in TH))
    lo = [1 - SW[(i, lam, C, 0.0, 1.0)]['bs'] / SW[(i, lam, C, 1.0, 1.0)]['bs'] for (lam, C) in [(-0.5, 1.0), (-0.75, 1.0)]
          for i in picks]
    report("F2 the brief's explicit-slice switches (EB.slice_pencil: th_t scales the trace-scalar block of the Hessian, "
           "th_TL the traceless-scalar block that carries Z h^ab nabla_a nabla_b phibar). th_t = 0 removes the threshold "
           "(and th_t = 1/2 too at lam = -1/2), th_t = 1.5 lowers it: the trace-scalar hair coupling drives the "
           "instability. th_TL = 0 or 1/2 lowers beta*: the traceless-scalar coupling is stabilising, as at beta_E = 0 "
           "(EB's F1). th_TL = 1.5 changes the mode index (the switched Hessian is no longer gauge invariant) and is "
           "excluded. th = 1 reproduces section B [numerical]", ok,
           f"th_TL = 0 lowers beta* by {min(lo):.0%} ... {max(lo):.0%}; {time.time() - t0:.0f} s")
    for x in rows:
        note(x)


# =============================================================================================== main

def main(argv):
    t00 = time.time()
    sel = [s.upper() for s in argv] or list('ABCDEF')
    if 'A' in sel:
        run_A()
    if not set(sel) & set('BCDEF'):
        finish(t00)
        return
    t0 = time.time()
    with Pool(3) as P0:
        built = dict(P0.map(job_build, ['super', 'small', 'sub']))
    S = {'super': built['super']['pts'], 'small': built['small']['pts'], 'small_triv': built['small']['triv'],
         'sub': built['sub']['pts']}
    note(f"saddles: 12 supercritical (r_b = {built['super']['rb']:.9f}, canonical counts {[sd.red for sd in S['super']]}); "
         f"phih = {', '.join(f'{sd.phih:.2f}' for sd in S['small'])} and Schwarzschild-AdS at r_b (canonical "
         f"{S['small_triv'].red}); EB's lens saddle g4 = -3, phih = 1.3 (r+ = {S['sub'][0].rp:.4f}); "
         f"{time.time() - t0:.0f} s")
    blob = pickle.dumps(S)
    nproc = max(1, (os.cpu_count() or 2) - 1)
    with Pool(nproc, initializer=_init_worker, initargs=(blob,)) as P:
        FU = run_B(P, S) if set(sel) & set('BCDEF') else None
        M1 = run_C(P, S, FU) if set(sel) & set('CDEF') else None
        Kl = run_D(P, S, FU, M1) if set(sel) & set('DEF') else None
        M2R = run_E(P, S, FU, M1, Kl) if set(sel) & set('EF') else None
        if 'F' in sel:
            run_F(P, S, FU, M2R, Kl)
    finish(t00)


def finish(t00):
    print("\n" + "=" * 110)
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} pass, {f} fail")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks pass, {time.time() - t00:.0f} s")


if __name__ == '__main__':
    main(sys.argv[1:])
