"""Einstein block-diagonal field-space metrics on hairy Einstein-scalar saddles: where the LMS rule fails (15 Oct 2026).

Follow-up of ../matter_window_hairy_2026-10-15/ (its NOTE.md sections 3.8, 3.9, 5, 8). The metrics are
    G = omega(r) [G_lam(h, h) + C p^2],   beta_E = 0,  C > 0,  -1 < lam < -1/n,
on the static l = 0 sector of Einstein-frame Einstein-scalar saddles in LMS's cavity. Notation:
    s = -(1 + n lam)/n > 0     (the conformal mode h = t g/n has norm -s t^2),     rho = C/s.
Pure trace + scalar ("the (t, p) system"): A = Hess restricted to h = t g/n plus p, with Dirichlet data at the wall;
T = int omega t^2, P = int omega p^2. S_t = A_tt - A_tp A_pp^-1 A_pt (the conformal Hessian with the scalar integrated
out), S_p = A_pp + A_pt (-A_tt)^-1 A_tp (the trace-dressed scalar operator), theta_1 = lowest eigenvalue of (-S_t, T).
The corner pencil is (A, diag(-T, rho P)): its eigenvalues are s mu at leading order as (s, C) -> 0 with C/s = rho.
Run
    python einstein_block_diagonal_checks.py              (all sections)
    python einstein_block_diagonal_checks.py A B          (selected sections)
Sections: A exact structure, B the (t, p) system on every saddle, C the explicit-slice engine, D the lens, E the
global scan, F coupling switches (the role of h^ab nabla_a nabla_b phibar), G new potentials, H J-weights omega.
Every check prints PASS or FAIL and a method tag: [symbolic], [exact], [numerical], [numerical, sampled].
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
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'matter_window_hairy_2026-10-15'))
import matter_window_hairy_checks as HW                       # noqa: E402

n = HW.n
F0V = HW.F0V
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


# =============================================================================================== saddles
# (potential (m2, g4), phih values, r+ values); 'super', 'second' and the first seven 'sub' points are the hairy note's
BRANCH_SPECS = {
    'super': ((-10.0, 1.0), [0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3], [0.3, 0.2, 0.1]),
    'second': ((-15.0, 2.0), [0.2, 0.5, 0.8, 1.1, 1.3, 1.5], [0.45, 0.3, 0.2]),
    'sub': ((-10.0, -3.0), [0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.35, 1.4, 1.5,
                            1.6, 1.7, 1.8, 2.0], []),
    'g4m1': ((-10.0, -1.0), [0.2, 0.5, 1.0, 1.5], []),
    'g4m05': ((-10.0, -0.5), [0.1, 0.5, 1.0], []),
}
KINDS = list(BRANCH_SPECS)
SAD = {}


def job_branch(kind):
    t0 = time.time()
    (m2, g4), phs, rps = BRANCH_SPECS[kind]
    br = HW.Branch(HW.Pot(m2, g4))
    step = 0.05 if kind in ('super', 'second') else 0.02
    pts = [br.at_phih(ph, step=step) for ph in phs] + [br.at_rp(rp) for rp in rps]
    for i, sd in enumerate(pts):
        sd.red = HW.reduced_info(sd)[0]
        sd.kind, sd.idx = kind, i
    return kind, br.rb, pts, time.time() - t0


def _init_worker(blob):
    SAD.update(pickle.loads(blob))
    HW.engine('E')


def lab(sd):
    return f"{sd.kind} r+={sd.rp:.3f}/phih={sd.phih:.2f}"


# =============================================================================================== forms and pencils

def forms(sd, lam, C, N=40, J=0.0):
    """Engine forms (Hess, norm, gauge penalty, gauge block) for omega = exp(2 J phibar) [G_lam + C p^2], Einstein frame,
    plus 'L': the collocated LMS slice condition (P^dag v)_r = 0 at every node and the wall data a = c = p = 0."""
    pot = sd.pot
    dom = HW.Domain(sd.rp, sd.r0, N)

    def bgv(rr):
        v = sd.at(rr)
        phE = v['ph']
        return dict(sig=v['sig'], V=v['V'], ph=phE, U=[pot.V(phE[0]), pot.V1(phE[0]), pot.V2(phE[0])])

    def met(rr):
        v = sd.at(rr)
        o, z = np.ones_like(rr), np.zeros_like(rr)
        w = np.exp(2 * J * v['ph'][0]) if J else o
        w1 = 2 * J * v['ph'][1] * w if J else z
        return dict(om=[w, w1], be=[0 * o, z], ce=[C * o])
    E = HW.engine('E')
    consts = (lam, F0V, 1.0, 0.0)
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
    for k in (0, 2, 3):                                          # node 0 is the wall
        e = np.zeros((1, 4 * N1))
        e[0, k * N1] = 1.0
        rows.append(e)
    M['L'] = np.vstack(rows)
    M['N'] = N
    return M


def slice_pencil(M, th_TL=1.0, th_t=1.0):
    """The physical pencil on the explicit slice S = null(L). th_TL scales the traceless-scalar cross block of the
    Hessian (it carries Z h^ab nabla_a nabla_b phibar), th_t the trace-scalar block; th = 1 is the true problem."""
    N1 = M['N'] + 1
    Hm = M['hess'].copy()
    if th_TL != 1.0 or th_t != 1.0:
        Pt = np.kron(np.outer([1.0, 1.0, 1.0], [1.0, 1.0, 2.0]) / 4, np.eye(N1))
        Ptl = np.eye(3 * N1) - Pt
        X = (th_t * Pt.T + th_TL * Ptl.T) @ Hm[:3 * N1, 3 * N1:]
        Hm[:3 * N1, 3 * N1:] = X
        Hm[3 * N1:, :3 * N1] = X.T
    S = sla.null_space(M['L'])
    Hs, Ns = S.T @ Hm @ S, S.T @ M['norm'] @ S
    Hs, Ns = (Hs + Hs.T) / 2, (Ns + Ns.T) / 2
    mu = sla.eig(Hs, Ns, right=False)
    mu = mu[np.isfinite(mu)]
    nH, nN = int(np.sum(np.linalg.eigvalsh(Hs) < 0)), int(np.sum(np.linalg.eigvalsh(Ns) < 0))
    Zg = sla.null_space(M['Cg'])
    gev = sla.eigh(Zg.T @ M['G'] @ Zg, Zg.T @ M['W'] @ Zg, eigvals_only=True)
    return dict(mu=mu, n=int(np.sum(mu.real < 0)), dimS=S.shape[1], nH=nH, nN=nN, index=nH - nN,
                nW=int(np.sum(gev < 0)), gmin=float(np.min(gev)))


def tp_blocks(sd, N=40, J=0.0):
    """Hess on pure trace (a = b = c = t/4) plus p, Dirichlet at the wall; trace mass T and scalar mass P (omega-weighted)."""
    N1 = N + 1
    M1 = forms(sd, -1.25, 0.0, N, J)                             # norm = -T on t (s = 1), 0 on p
    M2 = forms(sd, -0.25, 1.0, N, J)                             # norm = P on p, 0 on t
    Tm = np.zeros((4 * N1, 2 * N1))
    for k in range(3):
        Tm[k * N1:(k + 1) * N1, :N1] = 0.25 * np.eye(N1)
    Tm[3 * N1:, N1:] = np.eye(N1)
    keep = [j for j in range(2 * N1) if j not in (0, N1)]
    Tm = Tm[:, keep]
    A = Tm.T @ M1['hess'] @ Tm
    A = (A + A.T) / 2
    Tt = -(Tm.T @ M1['norm'] @ Tm)
    Pp = Tm.T @ M2['norm'] @ Tm
    it, ip = np.arange(N), np.arange(N, 2 * N)
    sym = lambda X: (X + X.T) / 2
    return dict(A=A, Att=A[np.ix_(it, it)], Atp=A[np.ix_(it, ip)], App=A[np.ix_(ip, ip)], T=sym(Tt[np.ix_(it, it)]),
                P=sym(Pp[np.ix_(ip, ip)]), N=N)


def inertia(X, tol=1e-11):
    e = np.linalg.eigvalsh((X + X.T) / 2)
    sc = max(1.0, float(np.max(np.abs(e))))
    return int(np.sum(e < -tol * sc)), int(np.sum(e > tol * sc))


def corner_pencil(B, rho):
    N = B['N']
    Nm = np.zeros((2 * N, 2 * N))
    Nm[:N, :N] = -B['T']
    Nm[N:, N:] = rho * B['P']
    w = sla.eig(B['A'], Nm, right=False)
    return w[np.isfinite(w)]


def corner_count(B, rho):
    return int(np.sum(corner_pencil(B, rho).real < 0))


def rho_star(B, lo=1e-4, hi=1e3, it=50):
    clo, chi = corner_count(B, lo), corner_count(B, hi)
    if clo == chi:
        return None
    for _ in range(it):
        mid = math.sqrt(lo * hi)
        if corner_count(B, mid) == clo:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def tp_data(sd, N=40, J=0.0, want_rho=True):
    B = tp_blocks(sd, N, J)
    Att, Atp, App = B['Att'], B['Atp'], B['App']
    St = Att - Atp @ np.linalg.solve(App, Atp.T)
    Sp = App - Atp.T @ np.linalg.solve(Att, Atp)
    th = sla.eigh(-(St + St.T) / 2, B['T'], eigvals_only=True)
    nu, Vp = sla.eigh(App, B['P'])
    mt, Vt = sla.eigh(-Att, B['T'])
    sp_ = sla.eigh((Sp + Sp.T) / 2, B['P'], eigvals_only=True)
    k12 = float(Vt[:, 0] @ Atp @ Vp[:, 0])                     # two-level model: lowest conformal and scalar levels only
    d = dict(nHtt=inertia(Att)[0], nHpp=inertia(App)[0], nSt_pos=inertia(St)[1], nSp=inertia(Sp)[0], theta1=float(th[0]),
             nu1=float(nu[0]), mt1=float(mt[0]), sigma1=float(sp_[0]), dim=N, B=B,
             St2=float(-mt[0] - k12 ** 2 / nu[0]))
    d['rho_star'] = rho_star(B) if (want_rho and th[0] < 0) else None
    return d


def eng(sd, s, C, N=40, J=0.0, keep=False):
    return HW.run(sd, -0.25 - s, 0.0, C, N=N, J=J, keep_vectors=keep)


def excess(sd, s, C, N=40, J=0.0):
    """LMS count minus the canonical count. At C = 0 the n_-(H_pp) scalar modes that run to -infinity are excluded."""
    R = eng(sd, s, C, N, J)
    ref = sd.red - (sd.nHpp if C == 0.0 else 0)
    return R['n_lms'] - ref, R


def s_star(sd, J=0.0, N=40, lo=1e-4, hi=0.74, it=36):
    f = lambda s: excess(sd, s, 0.0, N, J)[0]
    elo, ehi = f(lo), f(hi)
    if elo == ehi:
        return None, elo, ehi
    for _ in range(it):
        mid = math.sqrt(lo * hi)
        if f(mid) == elo:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi), elo, ehi


def c_star(sd, s, J=0.0, N=40, lo=1e-9, hi=10.0, it=40):
    """the largest C with an excess at fixed s (bisection in log C). Below C ~ 1e-10 the scalar tower sits at ~1e10
    and the discrete count is ill-conditioned, so the bracket starts at 1e-9."""
    f = lambda C: excess(sd, s, C, N, J)[0]
    elo, ehi = f(lo), f(hi)
    if elo == ehi:
        return None, elo, ehi
    for _ in range(it):
        mid = math.sqrt(lo * hi)
        if f(mid) == elo:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi), elo, ehi


# =============================================================================================== pool jobs

def job_tp(key):
    kind, i = key
    sd = SAD[kind][i]
    d40 = tp_data(sd, 40)
    d56 = tp_data(sd, 56, want_rho=False) if kind != 'super' else None
    d40.pop('B')
    if d56:
        d56.pop('B')
    # corner-pencil scan in rho
    B = tp_blocks(sd, 40)
    rhos = np.logspace(-4, 3, 71)
    cnt, mins = [], []
    for rho in rhos:
        w = corner_pencil(B, rho)
        cnt.append(int(np.sum(w.real < 0)))
        mins.append(float(np.min(w.real)))
    mode_index = inertia(B['A'])[0] - B['N']
    # Rayleigh quotient of the bare scalar operator at the profile (sigma r^2 dr)
    S_, ph_ = sd.nodal['sig'][0], sd.nodal['ph'][0]
    w = HW.cheb_ops(sd.slv.N)[3] * (sd.r0 - sd.rp) * S_ * sd.rn ** 2
    g4 = sd.pot.g4
    rq = 2 * g4 * np.sum(w * ph_ ** 4) / np.sum(w * ph_ ** 2)
    return key, d40, d56, cnt, mins, mode_index, float(rq)


def job_smallamp(g4):
    br = HW.Branch(HW.Pot(-10.0, g4))
    out = []
    for ph in (0.02, 0.05, 0.1):
        sd = br.at_phih(ph, step=0.01)
        sd.red = HW.reduced_info(sd)[0]
        sd.kind, sd.idx = 'g4', 0
        d = tp_data(sd, 40, want_rho=False)
        out.append(dict(ph=ph, red=sd.red, dT=sd.Tw - br.trivial_b.Tw, nu1=d['nu1'], theta1=d['theta1'], nHpp=d['nHpp']))
    return g4, out


def job_sstar(args):
    kind, i, J = args
    return args, s_star(SAD[kind][i], J=J)


def job_cstar(args):
    kind, i, s, J, N = args
    return args, c_star(SAD[kind][i], s, J=J, N=N)


def job_scan(args):
    kind, i, s, C = args
    sd = SAD[kind][i]
    if s <= 0.69:
        P = slice_pencil(forms(sd, -0.25 - s, C, 40))
        return args, 'x', P['n'] - sd.red, P['index'] - sd.red, P['nW'], P['gmin']
    R = eng(sd, s, C, 40)
    return args, 'e', R['n_lms'] - sd.red, 0, R['nW'], float(np.min(R['gev']))


def job_engine_check(args, N=40):
    kind, i, s, C = args
    sd = SAD[kind][i]
    R = eng(sd, s, C, N)
    return args, R['n_lms'] - sd.red, R['nW']


def job_engine_check_hi(args):
    """the confirmation run: N = 72 at lam = -0.99, where the discrete inertia is fragile, N = 56 elsewhere"""
    return job_engine_check(args, N=72 if args[2] > 0.7 else 56)


def job_switch(args):
    kind, i, s, C, thTL, tht = args
    P = slice_pencil(forms(SAD[kind][i], -0.25 - s, C, 40), th_TL=thTL, th_t=tht)
    return args, P['n'] - P['index'], P['index']


def job_switch_cstar(args):
    kind, i, s, thTL = args
    sd = SAD[kind][i]
    f = lambda C: (lambda P: P['n'] - P['index'])(slice_pencil(forms(sd, -0.25 - s, C, 40), th_TL=thTL))
    lo, hi = 1e-9, 1.0
    elo, ehi = f(lo), f(hi)
    if elo == ehi:
        return args, None
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        if f(mid) == elo:
            lo = mid
        else:
            hi = mid
    return args, math.sqrt(lo * hi)


def job_switch_sstar(args):
    kind, i, thTL = args
    sd = SAD[kind][i]
    f = lambda s: (lambda P: P['n'] - P['index'])(slice_pencil(forms(sd, -0.25 - s, 1e-6, 40), th_TL=thTL))
    lo, hi = 1e-3, 0.6
    elo, ehi = f(lo), f(hi)
    if elo == ehi:
        return args, None, elo, ehi
    for _ in range(36):
        mid = math.sqrt(lo * hi)
        if f(mid) == elo:
            lo = mid
        else:
            hi = mid
    return args, math.sqrt(lo * hi), elo, ehi


def job_overhang(args):
    kind, i, f, sstar = args
    sd = SAD[kind][i]
    s = f * sstar
    Cs = np.geomspace(1e-7, 1.0, 29)
    ex = [excess(sd, s, float(C))[0] for C in Cs]
    fail = [C for C, e in zip(Cs, ex) if e != 0]
    return args, ((float(min(fail)), float(max(fail)), len(fail), sorted(set(ex))) if fail else None)


def job_probe(args):
    kind, i, s, C, J, N = args
    return args, excess(SAD[kind][i], s, C, N, J)[0]


def job_omega(args):
    kind, i, J = args
    sd = SAD[kind][i]
    d = tp_data(sd, 40, J=J)
    cs = None
    if d['rho_star']:
        s = 5e-5
        c, _, _ = c_star(sd, s, J=J, lo=1e-9, hi=1e-2)
        cs = c / s if c else None
    return args, d['theta1'], d['rho_star'], cs


def job_lamW(args):
    kind, i, J = args
    sd = SAD[kind][i]
    g = lambda s: float(np.min(eng(sd, s, 0.0, 40, J)['gev']))
    lo, hi = 0.01, 0.74
    if not (g(lo) > 0 and g(hi) < 0):
        return args, None, g(hi), []
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    sW = 0.5 * (lo + hi)
    rows = []
    for ds in (0.03, 0.08):
        s = sW + ds
        if s > 0.745:
            continue
        for C in (1e-3, 0.3):
            R = eng(sd, s, C, 40, J)
            rows.append((s, C, R['n_lms'] - sd.red, R['nW']))
    return args, sW, None, rows


# =============================================================================================== A: exact structure

def run_A():
    section("A", "Exact structure of the Einstein block-diagonal family on hairy saddles")
    r = HW.r
    # A1 the gauge block
    t0 = time.time()
    nP = HW.l0_forms('E')['normP_sym']
    Xi = sp.Function('Xi')(r)
    extra = HW.ce * HW.om * HW.sig * r ** 2 * (Xi * HW.Vf * sp.diff(HW.phb, r)) ** 2
    d1 = sp.simplify(sp.expand(nP.subs(HW.be, 0) - nP.subs({HW.be: 0, HW.ce: 0}) - extra))
    report("A1 for beta_E = 0 the gauge block is the omega-weighted pure-gravity gauge block plus a non-negative matter "
           "term: G(L_xi g, xi.grad phibar) = omega[|L_xi g|^2 + lam (tr L_xi g)^2] + C omega (xi.grad phibar)^2. So n_W(C) "
           "<= n_W(0) for C >= 0, and n_W = 0 whenever the omega-weighted gravity gauge block is positive [symbolic]",
           d1 == 0, f"{time.time() - t0:.0f} s")
    # A2 the pointwise split
    t_, y1, y2, p_, lam_, C_ = sp.symbols('t y1 y2 p lam C')
    a, b, c = t_ / 4 + y1, t_ / 4 + y2, t_ / 4 - (y1 + y2) / 2
    Nd = sp.expand(a ** 2 + b ** 2 + 2 * c ** 2 + lam_ * (a + b + 2 * c) ** 2 + C_ * p_ ** 2)
    P_ = sp.Poly(Nd, t_, y1, y2, p_)
    cross = [P_.coeff_monomial(t_ * y1), P_.coeff_monomial(t_ * y2), P_.coeff_monomial(t_ * p_),
             P_.coeff_monomial(y1 * p_), P_.coeff_monomial(y2 * p_)]
    ok = all(sp.simplify(x) == 0 for x in cross) and sp.simplify(P_.coeff_monomial(t_ ** 2) - (1 + 4 * lam_) / 4) == 0
    report("A2 pointwise N-orthogonal split for beta_E = 0 (any omega): with h = t g/n + h^TL the norm is "
           "omega[|h^TL|^2 - s t^2 + C p^2], s = -(1+n lam)/n, with no trace-traceless, trace-scalar or traceless-scalar "
           "cross terms. Pure trace is the only negative-norm direction; the corner (s, C) -> 0 makes trace and scalar "
           "nearly null together [symbolic]", ok)
    # A3 the (t, p) system
    t0 = time.time()
    B1 = HW.build({}, K=1)
    E, Ephi = B1['E'], B1['Ephi']
    a1, b1, c1, p1 = B1['fields']
    gbs = [B1['g'][i].c[0].subs(HW.chi, 0).doit() for i in range(n)]
    T = sp.Function('T')(r)
    sub = {a1: T / 4, b1: T / 4, c1: T / 4}
    at = {HW.th0: sp.pi / 3}
    trE = sum(E[i][i].c[1].subs(HW.chi, 0).doit().subs(sub).doit() / gbs[i] for i in range(n))
    dEp = Ephi.c[1].subs(HW.chi, 0).doit().subs(sub).doit()
    box = lambda f: sp.diff(HW.sig * r ** 2 * HW.Vf * sp.diff(f, r), r) / (HW.sig * r ** 2)
    php = sp.diff(HW.phb, r)
    Z, F0 = HW.Z_s, HW.F0_s
    kap = 2 * HW.U0 / ((n - 2) * F0)
    claim_t = ((n - 2) * F0 / 4) * (sp.Rational(n - 1, n) * box(T) + kap * T) + sp.Rational(n - 2, 2) * Z * HW.Vf * php * \
        sp.diff(p1, r) + sp.Rational(n, 2) * HW.U1 * p1
    claim_p = -Z * box(p1) + HW.U2 * p1 + Z * sp.Rational(2 - n, 2 * n) * HW.Vf * sp.diff(T, r) * php + T * HW.U1 / n
    rules, _ = HW.bg_rules(B1)
    okt = sp.simplify(sp.together(HW.to_jet(sp.expand((trE - claim_t).subs(at)), (T, p1)).subs(rules))) == 0
    okp = sp.simplify(sp.together(HW.to_jet(sp.expand((dEp - claim_p).subs(at)), (T, p1)).subs(rules))) == 0
    report("A3 the (t, p) system on any static Einstein-scalar background (Einstein frame): for h = t g/n, "
           "g^ab dE_ab = ((n-2)F0/4)[((n-1)/n) box t + kappa(r) t] + ((n-2)/2) Z grad phibar.grad p + (n/2) U'(phibar) p and "
           "dE_phi = -Z box p + U'' p + Z ((2-n)/(2n)) grad t.grad phibar + (t/n) U'(phibar), modulo the background "
           "equations. No traceless component enters, so h^ab nabla_a nabla_b phibar drops out on pure trace. Hence "
           "A_tt = ((n-2)F0/(4n)) int[-((n-1)/n)|grad t|^2 + kappa t^2] < 0 wherever kappa = 2U/((n-2)F0) < 0, and A_pp is "
           "the bare scalar operator Z(-box) + U'' [symbolic]", okt and okp, f"{time.time() - t0:.0f} s")
    # A4 the definite-pencil lemma
    rng = np.random.default_rng(20261015)
    viol, minre, trials = 0, np.inf, 3000
    bad_found = 0
    for k in range(trials):
        m, q = int(rng.integers(1, 7)), int(rng.integers(1, 7))
        Am, Ap = rng.normal(size=(m, m)), rng.normal(size=(q, q))
        Hm = -(Am @ Am.T + 0.05 * np.eye(m))
        Hp = Ap @ Ap.T + 0.05 * np.eye(q)
        X = 3 * rng.normal(size=(m, q))
        Bm, Bp = rng.normal(size=(m, m)), rng.normal(size=(q, q))
        Nm, Np = -(Bm @ Bm.T + 0.05 * np.eye(m)), Bp @ Bp.T + 0.05 * np.eye(q)
        Hf = np.block([[Hm, X], [X.T, Hp]])
        Nf = sla.block_diag(Nm, Np)
        mu = sla.eig(Hf, Nf, right=False)
        minre = min(minre, float(np.min(mu.real)))
        viol += int(np.any(mu.real <= 0))
        # the same with one negative direction added to H_++ (q >= 2): excess = #(Re < 0) - (n_-(H) - n_-(N))
        if q >= 2:
            ev, U = np.linalg.eigh(Hp)
            ev[0] = -abs(ev[0]) - rng.uniform(0.1, 5)
            Hp2 = U @ np.diag(ev) @ U.T
            Hf2 = np.block([[Hm, X], [X.T, Hp2]])
            mu2 = sla.eig(Hf2, Nf, right=False)
            idx = int(np.sum(np.linalg.eigvalsh(Hf2) < 0)) - m
            bad_found += int(int(np.sum(mu2.real < 0)) > idx)
    report("A4 lemma (definite blocks): for an N-orthogonal split V = V- + V+ with N- < 0 < N+, H-- < 0 and H++ > 0 imply "
           "Re mu > 0 for every eigenvalue of (H, N), whatever the off-diagonal block (proof in NOTE section 2.3). Random "
           "pencils obey it; with one negative direction in H++ pencils with an excess exist, so the hypothesis is needed "
           "[numerical, sampled]", viol == 0 and minre > 0 and bad_found > 0,
           f"{trials} random pencils: violations {viol}, min Re mu {minre:.2e}; with H++ indefinite: {bad_found} with an "
           f"excess")
    # A5 the Rayleigh bound for the bare scalar operator
    ph_, m2_, g4_, L_ = sp.symbols('phi m2 g4 Lam')
    Vq = 2 * L_ + m2_ * ph_ ** 2 / 2 + g4_ * ph_ ** 4 / 4
    ok5 = sp.expand(sp.diff(Vq, ph_, 2) * ph_ - sp.diff(Vq, ph_) - 2 * g4_ * ph_ ** 3) == 0
    report("A5 on shell (box phibar = V'(phibar)) the profile itself gives <phibar, (-box + V'') phibar> = "
           "int phibar^2 [V''(phibar) - V'(phibar)/phibar] = 2 g4 int phibar^4 for the quartic. With phibar(r0) = 0 it is a "
           "Dirichlet test function, so for g4 < 0 the bare scalar operator A_pp has a negative level on every hairy "
           "saddle, whatever the backreaction or the thermodynamic stability [symbolic]", ok5)


# =============================================================================================== B: the (t, p) system

def run_B(P, S, TP):
    section("B", "The (t, p) system on every saddle: signs, the trace-dressed scalar, the corner pencil")
    allkeys = [(k, i) for k in KINDS for i in range(len(S[k]))]
    # B1 inertias
    okH = all(TP[key]['d40']['nHtt'] == TP[key]['d40']['dim'] for key in allkeys)
    nH = {k: sorted(set(TP[(k, i)]['d40']['nHpp'] for i in range(len(S[k])))) for k in KINDS}
    okP = nH['super'] == [0] and nH['second'] == [0] and nH['sub'] == [1] and nH['g4m1'] == [1] and nH['g4m05'] == [1]
    okS = all(TP[key]['d40']['nSt_pos'] == TP[key]['d40']['nHpp'] - TP[key]['d40']['nSp'] for key in allkeys)
    rq = all(TP[key]['d40']['nu1'] <= TP[key]['rq'] + 1e-9 and TP[key]['rq'] < 0 for key in allkeys
             if S[key[0]][key[1]].pot.g4 < 0)
    report("B1 on all 49 saddles: A_tt is negative definite (the conformal factor, kappa < 0); the bare scalar operator "
           "A_pp is positive on the supercritical branch (g4 = 1) and on the second potential (g4 = 2) and has exactly one "
           "negative Dirichlet level on every g4 < 0 saddle, below the Rayleigh bound 2 g4 <phibar^4>/<phibar^2> of A5; "
           "Haynsworth: n_+(S_t) = n_-(A_pp) - n_-(S_p) everywhere [numerical]", okH and okP and okS and rq,
           "n_-(A_pp) by branch: " + ", ".join(f"{k} {v}" for k, v in nH.items()))
    for k in ('sub', 'g4m1', 'g4m05'):
        note(f"{k} (m2, g4) = {BRANCH_SPECS[k][0]}: " + "; ".join(
            f"phih={S[k][i].phih:.2f}: canonical {S[k][i].red}, nu1 {TP[(k, i)]['d40']['nu1']:+.3f} (bound "
            f"{TP[(k, i)]['rq']:+.3f}), theta1 {TP[(k, i)]['d40']['theta1']:+.4f}, sigma1 {TP[(k, i)]['d40']['sigma1']:+.3f}"
            for i in range(len(S[k]))))
    note("super/second: min nu1 = " + f"{min(TP[(k, i)]['d40']['nu1'] for k in ('super', 'second') for i in range(len(S[k]))):.4f}"
         + "; min theta1 = " + f"{min(TP[(k, i)]['d40']['theta1'] for k in ('super', 'second') for i in range(len(S[k]))):.3f}")
    # B2 the sign change of theta_1 on the g4 = -3 branch
    sub = S['sub']
    th = [TP[('sub', i)]['d40']['theta1'] for i in range(len(sub))]
    th56 = [TP[('sub', i)]['d56']['theta1'] for i in range(len(sub))]
    dev = max(abs(a - b) for a, b in zip(th, th56))
    phs = [sd.phih for sd in sub]
    neg = [ph for ph, x in zip(phs, th) if x < 0]
    pos = [ph for ph, x in zip(phs, th) if x > 0]
    i0 = max(i for i, x in enumerate(th) if x > 0)
    phc = phs[i0] + (phs[i0 + 1] - phs[i0]) * th[i0] / (th[i0] - th[i0 + 1])
    ok = max(pos) < min(neg) and abs(max(pos) - 1.0) < 1e-9 and abs(min(neg) - 1.05) < 1e-9 and dev < 1e-8
    report("B2 along the subcritical branch (m2 = -10, g4 = -3) theta_1, the lowest conformal level with the scalar "
           "integrated out, decreases monotonically and changes sign between phih = 1.00 and 1.05 (phih_c ~ 1.0075 by "
           "interpolation): beyond it the conformal factor's response lifts the scalar's Dirichlet negative level "
           "(n_-(S_p) = 0 < n_-(A_pp) = 1). N = 40 and 56 agree [numerical]", ok,
           f"theta_1 = {', '.join(f'{x:+.4f}' for x in th)}; phih_c = {phc:.4f}; max |theta1(40) - theta1(56)| = {dev:.1e}")
    # B3 small amplitude
    t0 = time.time()
    g4s = [-0.25, -0.5, -1.0, -1.5, -2.0, -2.5, -3.0, -5.0]
    sm = dict(P.map(job_smallamp, g4s))
    ratio = [sm[g][0]['nu1'] / (g * sm[g][0]['ph'] ** 2) for g in g4s]
    th0 = [sm[g][0]['theta1'] for g in g4s]
    reds = [sm[g][0]['red'] for g in g4s]
    sgn = [x < 0 for x in th0]
    k = sgn.index(False)
    gstar = g4s[k - 1] + (g4s[k] - g4s[k - 1]) * th0[k - 1] / (th0[k - 1] - th0[k])
    i1 = reds.index(1)
    ok = (max(ratio) - min(ratio)) / np.mean(ratio) < 0.01 and sgn == [True] * 6 + [False] * 2 and reds == [0, 0] + [1] * 6 \
        and all(sm[g][0]['nHpp'] == 1 for g in g4s) and all(np.diff(th0) > 0)
    report("B3 near the bifurcation (phih = 0.02, m2 = -10): nu_1 / phih^2 is proportional to g4 (the backreaction drops "
           "out at O(phih^2), as A5 implies), so A_pp has a negative level for every g4 < 0; theta_1(0+) falls as g4 -> 0- "
           "(nu_1 -> 0 while the trace coupling stays O(phih)) and changes sign between g4 = -2.5 and -3. For g4 = -0.25 and "
           "-0.5 the saddles are thermodynamically stable (canonical count 0, T_w < T_b) and theta_1 < 0 already at the "
           "bifurcation [numerical]", ok,
           f"nu1/(g4 phih^2) = {', '.join(f'{x:.4f}' for x in ratio)}; theta1(0.02) = {', '.join(f'{x:+.3f}' for x in th0)} "
           f"for g4 = {g4s}; theta1(0+) = 0 at g4* ~ {gstar:.2f}; canonical counts {reds}; {time.time() - t0:.0f} s")
    note(f"tricritical point (canonical count 0 -> 1) between g4 = {g4s[i1 - 1]} and {g4s[i1]}: dT = "
         + ", ".join(f"{sm[g][0]['dT']:+.2e}" for g in g4s))
    # B4 the corner pencil
    rhos = np.logspace(-4, 3, 71)
    okA, okB, okC, table = True, True, True, []
    for key in allkeys:
        sd = S[key[0]][key[1]]
        d = TP[key]['d40']
        cnt, mins, mi = TP[key]['cnt'], TP[key]['mins'], TP[key]['mode_index']
        if d['nHpp'] == 0:
            okA &= all(c == 0 for c in cnt) and min(mins) > 0 and mi == 0
        elif d['theta1'] > 0:
            okB &= all(c == mi for c in cnt) and mi == 1
        else:
            rs = d['rho_star']
            okC &= mi == 0 and rs is not None and all(c == (2 if rho < rs * 0.999 else 0) for c, rho in zip(cnt, rhos)
                                                      if abs(rho / rs - 1) > 0.002)
            table.append(f"{sd.kind} phih={sd.phih:.2f}: rho* = {rs:.5f}; two-level |nu1|/m_t1 = {abs(d['nu1']) / d['mt1']:.5f} "
                         f"(ratio {abs(d['nu1']) / d['mt1'] / rs:.3f}); two-level S_t = {d['St2']:+.3f}")
    report("B4 the corner pencil (A, diag(-T, rho P)) for rho in [1e-4, 1e3]: (i) A_pp > 0 (supercritical, second "
           "potential): every eigenvalue has Re > 0 at every rho, by the lemma A4 (V- = trace, V+ = scalar); (ii) A_pp with "
           "one negative level and theta_1 > 0: count = mode index = 1 at every rho, no excess; (iii) theta_1 < 0: mode "
           "index 0, count 2 for rho < rho* and 0 above [numerical]", okA and okB and okC)
    for x in table:
        note(x)
    # B5 the two-level (per-level) model of the corner
    lens_s = [key for key in allkeys if TP[key]['d40']['theta1'] < 0]
    ratios = [abs(TP[key]['d40']['nu1']) / TP[key]['d40']['mt1'] / TP[key]['d40']['rho_star'] for key in lens_s]
    sub_St2 = [TP[('sub', i)]['d40']['St2'] for i in range(len(sub))]
    weak_St2 = [TP[(k, i)]['d40']['St2'] for k in ('g4m1', 'g4m05') for i in range(len(S[k]))]
    ok = min(ratios) > 1 and all(x < 0 for x in sub_St2) and all(x > 0 for x in weak_St2)
    report("B5 the two-level model (lowest conformal level and lowest scalar level only, i.e. the IR note's per-level "
           "pencil fed with the hair coupling) is not the criterion: on g4 = -3 its Schur complement S_t stays negative at "
           "every saddle, so it misses the onset at phih_c; on g4 = -1 and -0.5 (tiny |nu_1|) it gets the sign right. Its "
           "collision ratio |nu_1|/m_t1 (tachyonic scalar level against the bare conformal level) overestimates rho* at "
           "every lens saddle. The scalar soft mode's boost is spread over many conformal levels [numerical]", ok,
           f"two-level S_t on g4 = -3: {min(sub_St2):+.3f} ... {max(sub_St2):+.3f}; on g4 = -1, -0.5: "
           f"{min(weak_St2):+.3f} ... {max(weak_St2):+.3f}; (|nu1|/m_t1)/rho* = {min(ratios):.3f} ... {max(ratios):.3f}")


# =============================================================================================== C: explicit slice

def run_C(S):
    section("C", "The explicit-slice engine: an independent gauge treatment of the same physical pencil")
    pts = [(S['sub'][13], -0.3, 0.02), (S['sub'][13], -0.5, 1.0), (S['sub'][13], -0.26, 0.005), (S['sub'][13], -0.6, 0.04),
           (S['sub'][13], -0.85, 0.3), (S['super'][7], -0.5, 1.0), (S['super'][7], -0.9, 0.05), (S['super'][2], -0.3, 0.001),
           (S['g4m05'][1], -0.4, 1e-6), (S['second'][8], -0.7, 3.0)]
    ok, rows = True, []
    for (sd, lam, C) in pts:
        for N in (40, 56):
            R = HW.run(sd, lam, 0.0, C, N=N)
            Px = slice_pencil(forms(sd, lam, C, N))
            a = np.array(sorted([m['mu'] for m in R['phys']], key=abs))
            dev = max(np.min(np.abs(Px['mu'] - z)) / max(1, abs(z)) for z in a[:30])
            ok &= Px['n'] == R['n_lms'] and dev < 1e-7 and Px['index'] == sd.red and Px['nN'] == N and Px['dimS'] == 3 * N
            rows.append(f"{dev:.0e}")
    report("C1 the physical pencil restricted to the explicit slice S = {(P^dag v)_r = 0 at every node, a = c = p = 0 at "
           "the wall} (dim S = 3N, no gauge penalty) reproduces the hairy note's w-penalty engine: same LMS count, lowest "
           "30 eigenvalues to 1e-7, n_-(N|S) = N and mode index n_-(H|S) - n_-(N|S) = canonical count, at 10 points and "
           "N = 40, 56. It degenerates as lam -> -1 (the slice ODE's b' coefficient is 1 + lam); section E uses it for "
           "lam >= -0.94 only [numerical]", ok, "lowest-30 deviations " + ", ".join(rows))


# =============================================================================================== D: the lens

def lens_keys(S, TP):
    """every saddle with theta_1 < 0, plus the last g4 = -3 saddle before the sign change as a control"""
    keys = [(k, i) for k in KINDS for i in range(len(S[k])) if TP[(k, i)]['d40']['theta1'] < 0]
    return [('sub', i) for i, sd in enumerate(S['sub']) if abs(sd.phih - 1.0) < 1e-9] + keys


def set_lens(S, ss):
    for (args, (st, elo, ehi)) in ss.items():
        sd = S[args[0]][args[1]]
        sd.s_star, sd.lens_all_s = st, (st is None and elo == 2)


def run_D(P, S, TP):
    section("D", "The failure lens of the omega = 1 family: s*, the corner slope rho*, its shape and its crossings")
    t0 = time.time()
    keys = lens_keys(S, TP)
    ss = dict(P.map(job_sstar, [(k, i, 0.0) for (k, i) in keys]))
    set_lens(S, ss)
    ok1, rows = True, []
    for (k, i) in keys:
        sd, d = S[k][i], TP[(k, i)]['d40']
        st, elo, ehi = ss[(k, i, 0.0)]
        if d['theta1'] > 0:
            ok1 &= st is None and elo == 0 and ehi == 0
        else:
            ok1 &= elo == 2 and ((st is not None and ehi == 0) or (st is None and ehi == 2))
            if k == 'sub':
                ok1 &= st is not None
            if k == 'g4m05':
                ok1 &= st is None
        rows.append(f"{lab(sd)}: s* = {st if st is None else round(st, 5)} (lam* = "
                    f"{None if st is None else round(-0.25 - st, 4)}), excess {elo} -> {ehi}")
    sub_st = [S['sub'][i].s_star for (k, i) in keys if k == 'sub' and S['sub'][i].s_star]
    ok1 &= all(np.diff(sub_st) > 0)
    report("D1 the C -> 0 limit (the scalar tower leaves; the reduced pencil is gravity with the scalar's static response "
           "integrated out, a one-parameter problem in s): excess 2 for s < s*, 0 above. s* exists exactly where theta_1 < 0, "
           "grows with the hair on the g4 = -3 branch, and on the stable g4 = -0.5 saddles exceeds 0.74 (excess 2 up to "
           "lam = -0.99) [numerical]", ok1, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D2 the corner theorem: C*(s)/s -> rho*
    t0 = time.time()
    jobs = []
    for (k, i) in keys:
        sd = S[k][i]
        if TP[(k, i)]['d40']['theta1'] < 0:
            smax = min(sd.s_star if sd.s_star else 0.74, 0.1)
            for f in (0.01, 0.02):
                jobs.append((k, i, f * smax, 0.0, 40))
    cs = dict(P.map(job_cstar, jobs))
    ok2, rows = True, []
    for (k, i) in keys:
        if TP[(k, i)]['d40']['theta1'] >= 0:
            continue
        rs = TP[(k, i)]['d40']['rho_star']
        js = [j for j in jobs if j[0] == k and j[1] == i]
        (s1, c1), (s2, c2) = [(j[2], cs[j][0]) for j in js]
        r1, r2 = c1 / s1, c2 / s2
        ext = r1 - (r2 - r1) * s1 / (s2 - s1)
        ok2 &= abs(r1 / rs - 1) < 0.01 and abs(ext / rs - 1) < 0.003
        rows.append(f"{lab(S[k][i])}: rho*(tp) = {rs:.5f}; engine C*/s = {r1:.5f} at s = {s1:.2e}, {r2:.5f} at s = {s2:.2e}; "
                    f"linear extrapolation to s = 0: {ext:.5f}")
    report("D2 the corner theorem: as (s, C) -> 0 with C = rho s the LMS excess becomes that of the (t, p) corner pencil. "
           "The engine's boundary C*(s)/s at s = min(s*, 0.1)/100 matches rho* of B4 to 1%, and extrapolates to it to 0.3% "
           "[numerical]", ok2, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D3 the shape at phih = 1.3, convergence
    t0 = time.time()
    i13 = [i for i, sd in enumerate(S['sub']) if abs(sd.phih - 1.3) < 1e-9][0]
    sd = S['sub'][i13]
    st, rs = sd.s_star, TP[('sub', i13)]['d40']['rho_star']
    fr = [0.05, 0.2, 0.4, 0.6, 0.8, 0.9, 0.97]
    jobs = [('sub', i13, f * st, 0.0, 40) for f in fr] + [('sub', i13, f * st, 0.0, N) for f in (0.05, 0.6, 0.97)
                                                          for N in (56, 72)]
    cs = dict(P.map(job_cstar, jobs))
    shape = [(f, cs[('sub', i13, f * st, 0.0, 40)][0]) for f in fr]
    conv = [max(abs(cs[('sub', i13, f * st, 0.0, N)][0] / cs[('sub', i13, f * st, 0.0, 40)][0] - 1) for N in (56, 72))
            for f in (0.05, 0.6, 0.97)]
    ratios = [c / (f * st) / rs for f, c in shape]
    ok3 = all(np.diff(ratios) < 0) and ratios[0] < 1 and max(conv) < 1e-6
    report("D3 the lens at phih = 1.3: C*(s) rises like rho* s, peaks near s = 0.8 s* and falls to 0 at s*; C*(s)/(rho* s) "
           "decreases monotonically, so at this saddle C < rho* s is necessary for failure. N = 40, 56, 72 agree "
           "[numerical]", ok3,
           f"s* = {st:.5f}, rho* = {rs:.4f}; (s/s*, C*): " + ", ".join(f"({f}, {c:.5f})" for f, c in shape)
           + f"; max relative N-spread {max(conv):.1e}; {time.time() - t0:.0f} s")
    # D3b the width of every lens: C*(s)/(rho* s) at s/s*_eff = 0.2, 0.5, 0.8 (s*_eff = s*, or 0.74 if the lens spans)
    t0 = time.time()
    lens = [(k, i) for (k, i) in keys if TP[(k, i)]['d40']['theta1'] < 0]
    seff = {key: (S[key[0]][key[1]].s_star or 0.74) for key in lens}
    fr = (0.2, 0.5, 0.8)
    jobs = [(k, i, f * seff[(k, i)], 0.0, 40) for (k, i) in lens for f in fr]
    cs = dict(P.map(job_cstar, jobs))
    rows, okb, wid = [], True, {}
    for (k, i) in lens:
        rs = TP[(k, i)]['d40']['rho_star']
        vals = [cs[(k, i, f * seff[(k, i)], 0.0, 40)][0] for f in fr]
        rel = [v / (f * seff[(k, i)]) / rs for v, f in zip(vals, fr)]
        wid[(k, i)] = rel
        S[k][i].cstar_samples = [(f * seff[(k, i)], v) for v, f in zip(vals, fr)]
        okb &= all(v is not None for v in vals)
        if k == 'sub':
            okb &= max(rel) < 1
        rows.append(f"{lab(S[k][i])}: s*_eff = {seff[(k, i)]:.4f}; C* = {', '.join(f'{v:.3g}' for v in vals)} at s/s*_eff = "
                    f"{fr}; C*/(rho* s) = {', '.join(f'{x:.3f}' for x in rel)}")
    okb &= any(max(wid[key]) > 1 for key in lens if key[0] in ('g4m1', 'g4m05'))
    report("D3b the width of the lens away from the corner: on g4 = -3 C*(s) < rho* s at every sampled s (the corner slope "
           "bounds the lens), but on g4 = -1 and -0.5 the lens widens beyond the corner line (C*(s)/(rho* s) > 1 away from "
           "the corner); so C < rho* s is necessary for failure only on the g4 = -3 branch [numerical]", okb,
           f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D3c the tip: the lens overhangs s* slightly at finite C
    t0 = time.time()
    fin = [key for key in lens if S[key[0]][key[1]].s_star is not None]
    fs = (1.005, 1.02, 1.15)
    oh = dict(P.map(job_overhang, [(k, i, f, S[k][i].s_star) for (k, i) in fin for f in fs]))
    okc, rows = True, []
    for (k, i) in fin:
        r1, r2, r3 = [oh[(k, i, f, S[k][i].s_star)] for f in fs]
        okc &= r1 is not None and r1[0] > 1e-7 and r1[3] == [0, 2] and r3 is None
        okc &= r2 is None or (r2[0] > 1e-7 and r2[3] == [0, 2])
        rows.append(f"{lab(S[k][i])}: s* = {S[k][i].s_star:.5f}; " + "; ".join(
            f"s = {f} s*: " + ("none" if r is None else f"C in [{r[0]:.2e}, {r[1]:.2e}]") for f, r in zip(fs, (r1, r2, r3))))
    report("D3c the far tip: at C -> 0 the lens ends exactly at s* (D1), but at finite C it overhangs s* slightly. At "
           "s = 1.005 s* the rule still fails for an interval of C away from 0, never at the smallest C; at 1.15 s* nowhere. "
           "So the lens is bounded by a closed curve that meets the s axis at s* and has its tip just beyond it "
           "[numerical]", okc, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    # D4 the crossings are on the imaginary axis
    rowsC, rowsS = [], []
    s0 = 0.03
    cc = cs_ = None
    prev = None
    for C in np.linspace(0.6, 1.4, 17) * c_star(sd, s0)[0]:
        R = eng(sd, s0, float(C))
        pr = sorted([m['mu'] for m in R['phys'] if m['ns'] == 0 and m['mu'].imag > 0], key=lambda z: z.real)
        rowsC.append((float(C), R['n_lms'] - sd.red, pr[0]))
    prev = None
    for s in np.linspace(0.9, 1.1, 11) * st:
        R = eng(sd, float(s), 0.0)
        pr = sorted([m['mu'] for m in R['phys'] if m['ns'] == 0 and m['mu'].imag > 0], key=lambda z: z.real)
        rowsS.append((float(s), R['n_lms'] - (sd.red - sd.nHpp), pr[0]))
    flipC = [(a, b) for a, b in zip(rowsC, rowsC[1:]) if (a[2].real < 0) != (b[2].real < 0)]
    flipS = [(a, b) for a, b in zip(rowsS, rowsS[1:]) if (a[2].real < 0) != (b[2].real < 0)]
    ok4 = len(flipC) == 1 and len(flipS) == 1 and all(min(abs(x[2].imag), abs(y[2].imag)) > 5 for x, y in flipC + flipS) \
        and all((x[1] == 2) == (x[2].real < 0) for x in rowsC + rowsS)
    report("D4 both boundaries are crossings of a complex pair through the imaginary axis (|Im mu| > 5), as the homotopy "
           "argument requires: the excess is 2 exactly while the pair has Re mu < 0 (phih = 1.3; C across C*(s) at s = 0.03, "
           "and s across s* at C = 0) [numerical]", ok4,
           "; ".join(f"C={a[0]:.4f}->{b[0]:.4f}: pair {a[2]:.3f} -> {b[2]:.3f}" for a, b in flipC) + "; " +
           "; ".join(f"s={a[0]:.4f}->{b[0]:.4f}: pair {a[2]:.3f} -> {b[2]:.3f}" for a, b in flipS))
    # D4b what the excess is made of
    i05 = 1
    probes = [(sd, 1e-4, 1e-6), (sd, 1e-3, 1e-5), (sd, 0.03, 0.01), (S['g4m05'][i05], 0.5, 1e-7), (S['g4m05'][i05], 0.001, 1e-7)]
    comp = []
    for (x, s, C) in probes:
        R = eng(x, s, C)
        comp.append((lab(x), s, C, R['n_lms'] - x.red, R['n_negnorm'], R['n_cplx']))
    okc = all(e == 2 and e == 2 * a + b for (_, _, _, e, a, b) in comp) and any(a == 1 for (*_, a, b) in comp) and \
        any(b == 2 for (*_, a, b) in comp)
    report("D4b inside the lens the excess 2 is either one negative-norm unstable real mode (with its positive-norm partner) "
           "or one unstable complex pair, as the hairy note's bookkeeping excess = 2 #(negative-norm) + #(complex) "
           "requires; near s -> 0 and on the stable g4 = -0.5 saddles it is mostly the real negative-norm mode [numerical]",
           okc, "; ".join(f"{a} s={s} C={C}: excess {e} = 2x{nn} + {nc}" for (a, s, C, e, nn, nc) in comp))
    # D5 the zero modes
    t0 = time.time()
    tpnt = HW.turning()
    sdT = tpnt['sdH']
    zrows = []
    for s in (0.001, 0.01, 0.05, 0.15, 0.3, 0.5, 0.7):
        for C in (1e-5, 1e-3, 0.03, 1.0, 30.0, 1e3):
            R = HW.run(sdT, -0.25 - s, 0.0, C, N=48, keep_vectors=True)
            z = min(R['phys'], key=lambda m: abs(m['mu']))
            zrows.append((abs(z['mu']), z['ns']))
    brb = HW.Branch(HW.Pot(-10.0, 1.0))
    brows = []
    for lam in (-0.3, -0.6, -0.9):
        for C in (1e-4, 1e-2, 1.0, 100.0):
            R = HW.run(brb.trivial_b, lam, 0.0, C, N=44)
            z = min(R['phys'], key=lambda m: abs(m['mu']))
            brows.append((C * abs(z['mu']), z['ns']))          # the hair mode's eigenvalue is (scalar level)/C
    ok5 = all(a < 1e-6 and b == 1 for a, b in zrows) and all(a < 1e-9 and b == 1 for a, b in brows)
    report("D5 the zero modes read both transitions forwards for every omega = 1 metric of the family: at the supercritical "
           "turning point (phih = 1.14216) the mixed thermodynamic zero mode has positive norm on a 7 x 6 grid in (s, C), "
           "lam from -0.251 to -0.95 and C from 1e-5 to 1e3; at the bifurcation the hair zero mode (pure scalar, norm C int u^2) "
           "has positive norm for C from 1e-4 to 1e2 [numerical]", ok5,
           f"turning point: max |mu_0| {max(a for a, _ in zrows):.1e}, norm signs {sorted(set(b for _, b in zrows))}; "
           f"bifurcation: max C |mu_0| {max(a for a, _ in brows):.1e} (the scalar-level zero), norm signs "
           f"{sorted(set(b for _, b in brows))}; {time.time() - t0:.0f} s")


# =============================================================================================== E: global scan

def run_E(P, S, TP):
    section("E", "The whole omega = 1 family on every saddle: failures only in the lens")
    t0 = time.time()
    svals = list(np.round(np.concatenate([np.geomspace(5e-4, 0.05, 11), np.linspace(0.07, 0.69, 13), [0.74]]), 6))
    Cvals = list(np.geomspace(1e-6, 1e3, 28))
    keys = [(k, i) for k in KINDS for i in range(len(S[k]))]
    jobs = [(k, i, float(s), float(C)) for (k, i) in keys for s in svals for C in Cvals]
    res = P.map(job_scan, jobs, chunksize=16)                # explicit slice for s <= 0.69, w-penalty engine at s = 0.74
    first = {r[0]: r for r in res}
    nz = [r[0] for r in res if r[2] != 0]
    # every nonzero point is recomputed by the w-penalty engine, at N = 40 and at N = 56 (N = 72 at lam = -0.99)
    e40 = dict((a, b) for a, b, c in P.map(job_engine_check, [a for a in nz if first[a][1] == 'x']))
    e40.update({a: first[a][2] for a in nz if first[a][1] == 'e'})
    ehi = dict((a, b) for a, b, c in P.map(job_engine_check_hi, nz))
    conf = {a: ehi[a] for a in nz if e40[a] != 0 and e40[a] == ehi[a]}
    unconf = [a for a in nz if a not in conf]
    rng = np.random.default_rng(7)
    zeros = [r[0] for r in res if r[2] == 0 and r[1] == 'x']
    samp = [zeros[j] for j in rng.choice(len(zeros), size=400, replace=False)]
    chk0 = P.map(job_engine_check, samp)
    fails = {}
    for a, e in conf.items():
        fails.setdefault((a[0], a[1]), {}).setdefault(a[2], []).append((a[3], e))
    ok_exc = all(e == 2 for e in conf.values())
    ok_sad = all(TP[key]['d40']['theta1'] < 0 for key in fails)
    ok_lens = all(TP[key]['d40']['theta1'] < 0 and
                  (S[key[0]][key[1]].lens_all_s or (S[key[0]][key[1]].s_star is not None and
                                                     s < 1.15 * S[key[0]][key[1]].s_star))
                  for key, by_s in fails.items() for s in by_s)
    # at fixed s < s* the failing C form an initial segment of the C grid (the lens lies below a curve C*(s)); in the
    # overhang s* <= s < 1.15 s* (D3c) they form an interval away from C = 0
    ok_seg = True
    for key, by_s in fails.items():
        sd_ = S[key[0]][key[1]]
        for s, lst in by_s.items():
            cs_ = sorted(C for C, _ in lst)
            seg = [C for C in Cvals if cs_[0] * (1 - 1e-12) <= C <= cs_[-1] * (1 + 1e-12)]
            if sd_.lens_all_s or s < sd_.s_star:
                ok_seg &= cs_ == [C for C in Cvals if C <= cs_[-1] * (1 + 1e-12)]
            else:
                ok_seg &= cs_ == seg and cs_[0] > Cvals[0]
    # the corner column s = 5e-4 follows rho*
    ok_cor = True
    for (k, i) in keys:
        d = TP[(k, i)]['d40']
        if d['theta1'] >= 0:
            continue
        lst = fails.get((k, i), {}).get(svals[0], [])
        bnd = d['rho_star'] * svals[0]
        failing = set(C for C, _ in lst)
        ok_cor &= all((C in failing) for C in Cvals if C < 0.95 * bnd) and all(C < 1.05 * bnd for C in failing)
    nW = max(r[4] for r in res)
    gmin = min(r[5] for r in res)
    un_type = sorted(set((round(a[2], 3), e40[a], ehi[a]) for a in unconf))
    ok_un = all(a[2] > 0.7 or first[a][1] == 'x' and e40[a] == 0 for a in unconf)
    ok = ok_exc and ok_sad and ok_lens and ok_seg and ok_cor and ok_un and nW == 0 and gmin > 0 and \
        all(e == 0 for (_, e, _) in chk0)
    report("E1 34300 points (49 saddles of five branches x 25 values of s from 5e-4 to 0.74, i.e. lam = -0.2505 ... -0.99, "
           "x 28 values of C from 1e-6 to 1e3). Every failure confirmed by the w-penalty engine at two resolutions has excess "
           "exactly 2, lies on a saddle with theta_1 < 0, below 1.15 s* (or anywhere in s when the lens spans the window); at "
           "fixed s < s* the failing C form an initial segment (the lens lies below a curve C*(s)), and in the overhang "
           "s >= s* an interval away from C = 0 (D3c); in the corner column s = 5e-4 the boundary is rho* s. Saddles with "
           "theta_1 > 0, the whole supercritical branch and the second "
           "potential included, never fail. n_W = 0 and the gauge block is positive everywhere. Unconfirmed nonzero points "
           "are explicit-slice artifacts or N-dependent counts at lam = -0.99 [numerical, sampled]", ok,
           f"nonzero in the scan {len(nz)}, confirmed {len(conf)}, unconfirmed {len(unconf)} (types (s, excess N=40, excess "
           f"hi-N): {un_type}); 400 sampled zeros rechecked by the engine: {sum(1 for (_, e, _) in chk0 if e != 0)} disagree; "
           f"max n_W {nW}; min gauge eigenvalue {gmin:.3g}; sub-checks (excess 2, theta_1 < 0, s-range, C-segments, corner "
           f"column, unconfirmed type) = {ok_exc}, {ok_sad}, {ok_lens}, {ok_seg}, {ok_cor}, {ok_un}; {time.time() - t0:.0f} s")
    for key in sorted(fails):
        d, by_s = TP[key]['d40'], fails[key]
        allf = [(s, C) for s, lst in by_s.items() for C, _ in lst]
        note(f"{lab(S[key[0]][key[1]])}: {len(allf)} failing grid points, s up to {max(s for s, _ in allf):.3g}; max C/s "
             f"{max(C / s for s, C in allf):.3g} (rho* {d['rho_star']:.4f}); max C {max(C for _, C in allf):.3g}")
    return res


# =============================================================================================== F: coupling switches

def run_F(P, S, TP):
    section("F", "Coupling switches on the explicit slice: what makes the corner, and what closes the lens")
    t0 = time.time()
    i13 = [i for i, sd in enumerate(S['sub']) if abs(sd.phih - 1.3) < 1e-9][0]
    ths = (0.0, 0.5, 1.0, 1.5)
    sa, sb = 5e-4, 1e-3
    cst = dict(P.map(job_switch_cstar, [('sub', i13, s, th) for th in ths for s in (sa, sb, 0.002)]))
    sst = dict((a, (b, c, d)) for a, b, c, d in P.map(job_switch_sstar, [('sub', i13, th) for th in ths]))
    rs = TP[('sub', i13)]['d40']['rho_star']
    ext, slope2 = [], []
    for th in ths:
        ra, rb = cst[('sub', i13, sa, th)] / sa, cst[('sub', i13, sb, th)] / sb
        ext.append(ra - (rb - ra) * sa / (sb - sa))
        slope2.append(cst[('sub', i13, 0.002, th)] / 0.002)
    ok1 = all(abs(x / rs - 1) < 0.003 for x in ext) and max(slope2) - min(slope2) > 0.01
    s0, s05, s1, s15 = [sst[('sub', i13, th)] for th in ths]
    ok2 = s0[0] is None and s0[1] == 2 and s0[2] == 2 and s05[0] is None and s05[2] == 2 and s1[0] is not None \
        and abs(s1[0] / S['sub'][i13].s_star - 1) < 0.01 and s15[0] is not None and s15[0] < s1[0]
    report("F1 scaling the traceless-scalar coupling (the cross block that carries Z h^ab nabla_a nabla_b phibar) by "
           "theta_TL on the exact slice, phih = 1.3: the corner slope extrapolated to s = 0 is rho* of the (t, p) pencil "
           "whatever theta_TL (the corner is the (t, p) system, theorem D2; theta_TL only changes the O(s) correction), but "
           "the far end moves: with theta_TL = 0 or 0.5 the excess persists to lam = -0.85 (no s* below 0.6), at theta_TL = 1 "
           "s* is that of D1, at 1.5 it is smaller. The h^ab nabla nabla phibar coupling is what confines the failure to the "
           "corner [numerical]", ok1 and ok2,
           f"rho*(tp) = {rs:.5f}; corner slope extrapolated to s = 0: {', '.join(f'{x:.5f}' for x in ext)} for theta_TL = "
           f"{ths}; C*/s at s = 0.002: {', '.join(f'{x:.4f}' for x in slope2)}; s*(theta_TL) = "
           + ", ".join(str(None if x[0] is None else round(x[0], 5)) for x in (s0, s05, s1, s15)) + f"; {time.time() - t0:.0f} s")
    grid = [('sub', i13, s, C, 1.0, th) for th in (0.0, 0.5) for s in (0.002, 0.01, 0.05, 0.1, 0.2, 0.35)
            for C in (1e-6, 1e-4, 1e-3, 0.01, 0.1, 1.0)]
    sw = P.map(job_switch, grid)
    z0 = [r for r in sw if r[0][5] == 0.0 and r[1] != 0]
    z5 = [r for r in sw if r[0][5] == 0.5 and r[1] != 0]
    report("F2 scaling the trace-scalar coupling by theta_t: at theta_t = 0 the (t, p) system decouples, n_+(S_t) = 0 and "
           "the lens disappears (no excess for s <= 0.35); at theta_t = 0.5 it is already gone [numerical]",
           len(z0) == 0 and len(z5) == 0, f"failing points: theta_t = 0: {len(z0)}, 0.5: {len(z5)} of {len(sw) // 2} each")


# =============================================================================================== G: new potentials

def run_G(P, S, TP):
    section("G", "New potentials: the criterion predicts failures on stable saddles and from the bifurcation on")
    t0 = time.time()
    jobs, expect = [], {}
    for (k, i) in [('g4m1', j) for j in range(4)] + [('g4m05', j) for j in range(3)]:
        rs = TP[(k, i)]['d40']['rho_star']
        for (s, C, e) in ((1e-3, 0.3 * rs * 1e-3, 2), (1e-3, 3 * rs * 1e-3, 0)):
            for N in (40, 56):
                jobs.append((k, i, s, C, 0.0, N))
                expect[(k, i, s, C, 0.0, N)] = e
    for i in range(3):
        for s in (0.001, 0.1, 0.3, 0.6, 0.74):
            for N in (40, 56):
                jobs.append(('g4m05', i, s, 1e-7, 0.0, N))
                expect[('g4m05', i, s, 1e-7, 0.0, N)] = 2
        jobs.append(('g4m05', i, 0.3, 1.0, 0.0, 40))
        expect[('g4m05', i, 0.3, 1.0, 0.0, 40)] = 0
    res = dict(P.map(job_probe, jobs))
    bad = [a for a in jobs if res[a] != expect[a]]
    th = {k: [TP[(k, i)]['d40']['theta1'] for i in range(len(S[k]))] for k in ('g4m1', 'g4m05')}
    red = {k: [sd.red for sd in S[k]] for k in ('g4m1', 'g4m05')}
    ok = not bad and all(x < 0 for v in th.values() for x in v) and red['g4m05'] == [0, 0, 0] and red['g4m1'] == [1] * 4
    report("G1 two branches not used to build the criterion. m2 = -10, g4 = -1 (subcritical): theta_1 < 0 already at "
           "phih = 0.2, and at s = 1e-3 the engine finds excess 2 at C = 0.3 rho* s and 0 at C = 3 rho* s on every saddle. "
           "g4 = -0.5: the saddles are thermodynamically stable (canonical count 0), theta_1 < 0, and Einstein "
           "block-diagonal metrics with C = 1e-7 over-count by 2 for every lam from -0.251 to -0.99, while C = 1 agrees. "
           "N = 40 and 56 agree [numerical]", ok,
           f"theta1 g4=-1: {', '.join(f'{x:+.2f}' for x in th['g4m1'])}; g4=-0.5: {', '.join(f'{x:+.2f}' for x in th['g4m05'])}; "
           f"rho*: " + ", ".join(f"{TP[(k, i)]['d40']['rho_star']:.4f}" for k in ('g4m1', 'g4m05') for i in range(len(S[k])))
           + f"; disagreements with the prediction {bad}; {time.time() - t0:.0f} s")


# =============================================================================================== H: J-weights

def run_H(P, S, TP):
    section("H", "J-weights omega = exp(2 J phibar): the lens is universal, the gauge block is not")
    t0 = time.time()
    sidx = {round(sd.phih, 2): i for i, sd in enumerate(S['sub'])}
    keys = [('sub', sidx[x]) for x in (0.9, 1.1, 1.3, 1.6)]
    om = dict((a, (b, c, d)) for a, b, c, d in P.map(job_omega, [(k, i, J) for (k, i) in keys for J in (0.5, 1.0, -2.0)]))
    ok, rows = True, []
    for (k, i) in keys:
        th1 = TP[(k, i)]['d40']['theta1']
        for J in (0.5, 1.0, -2.0):
            th, rs, cs = om[(k, i, J)]
            ok &= (th < 0) == (th1 < 0)
            if th < 0:
                ok &= rs is not None and cs is not None and abs(cs / rs - 1) < 0.01
            rows.append(f"phih={S[k][i].phih:.2f} J={J}: theta1 {th:+.4f}" + (f", rho* {rs:.4f}, engine C*/s {cs:.4f}" if rs else ""))
    report("H1 the existence of the lens does not depend on omega (n_+(S_t) is a property of the Hessian alone; only the "
           "positive mass T scales), and the corner slope of the omega-weighted family is again the (t, p) pencil's rho*(omega), "
           "to 1% at s = 5e-5 [numerical]", ok, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    t0 = time.time()
    picks = [('super', 3), ('super', 11), ('sub', sidx[1.3]), ('second', 8)]
    lw = dict((a, (b, c, d)) for a, b, c, d in P.map(job_lamW, [(k, i, J) for (k, i) in picks for J in (0.25, 0.5, 1.0, -2.0)]))
    ok, rows = True, []
    for (k, i) in picks:
        sws = []
        for J in (0.25, 0.5, 1.0):
            sW, gend, beyond = lw[(k, i, J)]
            sws.append(sW)
            ok &= all(e == w for (_, _, e, w) in beyond) and (sW is None or not beyond or
                                                               any(w > 0 for (_, _, _, w) in beyond))
            rows.append(f"{lab(S[k][i])} J={J}: lam_W = {None if sW is None else round(-0.25 - sW, 4)}; beyond: "
                        + ", ".join(f"(s={a:.3f}, C={b}): excess {e}, n_W {w}" for (a, b, e, w) in beyond))
        known = [x for x in sws if x is not None]
        ok &= all(np.diff(known) < 0) and len(known) >= 2
        sWm, gend, _ = lw[(k, i, -2.0)]
        ok &= sWm is None and gend > 0
        rows.append(f"{lab(S[k][i])} J=-2: gauge block positive up to lam = -0.99 (lowest eigenvalue {gend:.3g})")
    # precursors: just above lam_W the block is positive but small and pairs / negative-norm modes appear
    pre = [(s, C, N, excess(S['super'][3], s, C, N, 1.0)) for s in (0.5, 0.55) for C in (1e-3, 0.3) for N in (40, 56)]
    pre_rows = [(s, C, N, e, R['nW'], R['n_negnorm'], R['n_cplx'], float(np.min(R['gev']))) for (s, C, N, (e, R)) in pre]
    ok &= any(e == 2 and w == 0 for (_, _, _, e, w, _, _, _) in pre_rows) and \
        all(a[3] == b[3] for a, b in zip(pre_rows[::2], pre_rows[1::2]))
    report("H2 a second failure, specific to non-constant omega: for J > 0 (omega largest at the horizon) the omega-weighted "
           "gravity gauge block degenerates at lam_W(J, saddle) and is indefinite below it; there the excess equals n_W "
           "(odd values occur). lam_W moves toward -1/4 as J grows and as the hair grows; for J = -2 the block stays "
           "positive. Just above lam_W, while the block is positive but small, complex pairs or negative-norm modes "
           "already appear (excess 2 with n_W = 0). omega = 1 has no such threshold (E1: lowest gauge eigenvalue >= 6) "
           "[numerical]", ok, f"{time.time() - t0:.0f} s")
    for x in rows:
        note(x)
    for (s, C, N, e, w, nn, nc, g) in pre_rows:
        note(f"precursor, super phih=0.70, J = 1, s = {s} (lam = {-0.25 - s}), C = {C}, N = {N}: excess {e}, n_W {w}, "
             f"negative-norm unstable {nn}, unstable complex {nc}, lowest gauge eigenvalue {g:.3g}")


# =============================================================================================== main

def main(argv):
    t00 = time.time()
    sel = [s.upper() for s in argv] or list('ABCDEFGH')
    if 'A' in sel:
        run_A()
    if not set(sel) & set('BCDEFGH'):
        finish(t00)
        return
    t0 = time.time()
    with Pool(min(len(KINDS), os.cpu_count() or 1)) as P0:
        built = P0.map(job_branch, KINDS)
    S, RB = {}, {}
    for kind, rb, pts, dt in built:
        S[kind], RB[kind] = pts, rb
    note("saddles: " + "; ".join(f"{k} (m2, g4) = {BRANCH_SPECS[k][0]}, r_b = {RB[k]:.6f}, {len(S[k])} saddles, canonical "
                                 f"counts {[sd.red for sd in S[k]]}" for k in KINDS) + f"; {time.time() - t0:.0f} s")
    blob = pickle.dumps(S)
    nproc = max(1, (os.cpu_count() or 2) - 1)
    with Pool(nproc, initializer=_init_worker, initargs=(blob,)) as P:
        t0 = time.time()
        TP = {}
        for key, d40, d56, cnt, mins, mi, rq in P.map(job_tp, [(k, i) for k in KINDS for i in range(len(S[k]))]):
            TP[key] = dict(d40=d40, d56=d56, cnt=cnt, mins=mins, mode_index=mi, rq=rq)
            S[key[0]][key[1]].nHpp = d40['nHpp']
        note(f"(t, p) data on {len(TP)} saddles: {time.time() - t0:.0f} s")
        blob = pickle.dumps(S)                       # now with nHpp
    with Pool(nproc, initializer=_init_worker, initargs=(blob,)) as P:
        if 'B' in sel:
            run_B(P, S, TP)
        if 'C' in sel:
            run_C(S)
        needs_lens = set(sel) & set('DEFGH')
        if needs_lens:
            if 'D' in sel:
                run_D(P, S, TP)
            else:
                set_lens(S, dict(P.map(job_sstar, [(k, i, 0.0) for (k, i) in lens_keys(S, TP)])))
        blob = pickle.dumps(S)                       # now with s_star
    with Pool(nproc, initializer=_init_worker, initargs=(blob,)) as P:
        if 'E' in sel:
            run_E(P, S, TP)
        if 'F' in sel:
            run_F(P, S, TP)
        if 'G' in sel:
            run_G(P, S, TP)
        if 'H' in sel:
            run_H(P, S, TP)
    finish(t00)


def finish(t00):
    print("\n" + "=" * 110)
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} pass, {f} fail")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks pass, {time.time() - t00:.0f} s")


if __name__ == '__main__':
    main(sys.argv[1:])
