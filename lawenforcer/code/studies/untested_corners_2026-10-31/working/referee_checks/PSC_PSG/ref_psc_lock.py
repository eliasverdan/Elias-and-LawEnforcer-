"""ref_psc_lock.py -- referee check of PSC REPORT 3.5.1 (Majorana kinetic lock) and 3.5.2 (partner lock).

Independent of the test's code: own cutoff definitions, mpmath / scipy quadrature (no Feynman-parameter engine from
psc_common.py).  Parts:
 (A) the identity  int_0^M f = (2/pi) int_0^M sqrt(s/(M-s)) pi_H(4s) ds,  pi_H(q) = int_0^1 f(xi(1-xi) q) dxi,
     evaluated as a NESTED mpmath tanh-sinh quadrature in the original variables (no arcsine substitution, no
     exchange of integrals), for cutoffs of my own choosing, including non-family shapes (Gaussian dip, rational,
     polynomial-modulated, a DISCONTINUOUS step dip) at M = 1e-6, 3e-4, 1e-2, 0.3.
 (B) the partner-lock conclusion: Gamma_P(q)/(8/16pi^2) = q pi_H(q) - 2 int_0^M f on a dense grid of (0, 4M]:
     negative somewhere; a zero in (0, 4M) when int_0^M f < 0.
 (C) an LP in a 120-function hat basis on [0, M] (M = 1 by scale invariance): is there ANY f with int_0^M f = -1
     (local rank-one preference) and Gamma_P(q_j) >= -delta on a grid of (0, 4M]?  Minimise delta.
 (D) sharpness of the hypothesis "radius held by a function of tr HH^dag": add a NON-spectral single trace
     -lam tr (HH^dag)^2 to the e^{-u} action.  Then Li holds (global fixed-norm minimum on the simplex at rank one)
     while the partner kernel is positive at every q >= 0 (the multiplier picks up 2 lam M).
 (E) the radial mode: a radius-fixing g(tr HH^dag) adds g''-terms to the radial direction only (so the REPORT's
     "any function of tr HH^dag gives the same quadratic form" holds for the 71 non-radial directions, not the radial).
Writes ref_psc_lock_output.txt and ref_psc_lock.json.
"""
import json
import os
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


mp.mp.dps = 25


def C2bump(x):
    x = mp.mpf(x)
    return (1 - x * x) ** 3 if abs(x) < 1 else mp.mpf(0)


def make_cutoffs(M):
    """(name, f(u) as mpmath function, breakpoints in u) -- my own shapes; parameter a set from a local threshold."""
    M = mp.mpf(M)
    out = []
    # 1 two exponentials (R1 type), b = 5
    b = mp.mpf(5)
    base = lambda a: (lambda u: mp.e ** (-u) - a * mp.e ** (-b * u))
    i1 = lambda a: mp.quad(base(a), [0, M])
    athr = mp.findroot(lambda a: i1(a), 1 + 3 * M)
    out.append(('2exp b=5 a=1.2*thr', base(athr * mp.mpf('1.0') + (athr - 1) * mp.mpf('0.2')), []))
    # 2 damped cosine, omega M = 5.0 (R2 type)
    om = mp.mpf(5) / M
    out.append(('e^-u cos(5u/M)', lambda u: mp.e ** (-u) * mp.cos(om * u), []))
    # 3 C^2 bump dip at u0 = M/2, w = M/4 (R3 type)
    u0, w = M / 2, M / 4
    fb = lambda a: (lambda u: mp.e ** (-u) - a * C2bump((u - u0) / w))
    ib = mp.quad(lambda u: C2bump((u - u0) / w), [u0 - w, u0, u0 + w])
    athr_b = mp.quad(lambda u: mp.e ** (-u), [0, M]) / ib
    out.append(('C2 bump dip u0=M/2 w=M/4 a=1.3*thr', fb(athr_b * mp.mpf('1.3')), [u0 - w, u0, u0 + w]))
    # 4 Gaussian dip (not in the family)
    g0, gw = mp.mpf('0.7') * M, mp.mpf('0.15') * M
    fg = lambda a: (lambda u: mp.e ** (-u) - a * mp.e ** (-((u - g0) / gw) ** 2))
    ig = mp.quad(lambda u: mp.e ** (-((u - g0) / gw) ** 2), [0, g0, M])
    athr_g = mp.quad(lambda u: mp.e ** (-u), [0, M]) / ig
    out.append(('Gaussian dip at 0.7M width 0.15M a=1.5*thr', fg(athr_g * mp.mpf('1.5')), [g0]))
    # 5 rational: (1+u)^-3 - a (1 + u/(3M))^-4
    fr = lambda a: (lambda u: (1 + u) ** -3 - a * (1 + u / (3 * M)) ** -4)
    ir = mp.quad(lambda u: (1 + u / (3 * M)) ** -4, [0, M])
    athr_r = mp.quad(lambda u: (1 + u) ** -3, [0, M]) / ir
    out.append(('rational (1+u)^-3 - a(1+u/3M)^-4 a=1.1*thr', fr(athr_r * mp.mpf('1.1')), []))
    # 6 polynomial-modulated: e^-u (1 - c u/M + 0.3 (u/M)^2), c chosen 20% beyond the local threshold
    fp = lambda c: (lambda u: mp.e ** (-u) * (1 - c * u / M + mp.mpf('0.3') * (u / M) ** 2))
    cthr = mp.findroot(lambda c: mp.quad(fp(c), [0, M]), 2)
    out.append(('e^-u (1 - c u/M + 0.3 u^2/M^2) c=1.2*thr', fp(cthr * mp.mpf('1.2')), []))
    # 7 DISCONTINUOUS step dip on [0.4M, 0.8M] (outside 'C^2'; the identity needs only L^1)
    s1, s2 = mp.mpf('0.4') * M, mp.mpf('0.8') * M
    fs = lambda a: (lambda u: mp.e ** (-u) - (a if s1 <= u <= s2 else 0))
    athr_s = mp.quad(lambda u: mp.e ** (-u), [0, M]) / (s2 - s1)
    out.append(('step dip on [0.4M,0.8M] a=1.05*thr (discontinuous)', fs(athr_s * mp.mpf('1.05')), [s1, s2]))
    # 8 positive heat kernel (no Li): the partner kernel must be negative at q = 0
    out.append(('e^-u (positive; no Li)', lambda u: mp.e ** (-u), []))
    return out


def piH(f, q, bps):
    """pi_H(q) = int_0^1 f(xi(1-xi) q) dxi = 2 int_0^{1/2} ...; split at the xi where xi(1-xi)q hits a breakpoint."""
    q = mp.mpf(q)
    pts = [mp.mpf(0), mp.mpf('0.5')]
    for c in bps:
        if 0 < c < q / 4:
            pts.append((1 - mp.sqrt(1 - 4 * c / q)) / 2)
    pts = sorted(set(pts))
    return 2 * mp.quad(lambda x: f(x * (1 - x) * q), pts)


def rhs_identity(f, M, bps):
    M = mp.mpf(M)
    pts = [mp.mpf(0)] + sorted(set([mp.mpf(c) / 4 * 4 for c in bps if 0 < c < M])) + [M]
    # pi_H(4s) has kinks where 4 s/4 = s crosses a breakpoint c (argument max = s); split the outer integral there
    return 2 / mp.pi * mp.quad(lambda s: mp.sqrt(s / (M - s)) * piH(f, 4 * s, bps), pts)


res = dict(A=[], B=[], C={}, D={}, E={})
log('(A) identity int_0^M f = (2/pi) int_0^M sqrt(s/(M-s)) pi_H(4s) ds, nested tanh-sinh (mp.dps = 25)')
log('(B) partner kernel / (8/16pi^2) = q pi_H(q) - 2 int_0^M f on 800 points of (0, 4M] (+ 150 near 0)')
for M in (1e-6, 3e-4, 1e-2, 0.3):
    for name, f, bps in make_cutoffs(M):
        lhs = mp.quad(f, [0] + [c for c in bps if 0 < c < M] + [M])
        rhs = rhs_identity(f, M, bps)
        scale = M * max(abs(f(mp.mpf(M) * k / 50)) for k in range(51))
        rel = float(abs(lhs - rhs) / scale)
        # (B) partner kernel on a grid (scipy-speed: use mp at modest precision)
        qs = np.concatenate([np.linspace(4 * M / 800, 4 * M, 800), np.geomspace(1e-6 * M, 4 * M / 800, 150)])
        qs = np.unique(qs)
        mp.mp.dps = 15
        G = np.array([float(q * piH(f, q, bps) - 2 * lhs) for q in qs])
        mp.mp.dps = 25
        G0 = float(-2 * lhs)
        sg = np.sign(np.concatenate([[G0], G]))
        ch = np.where(sg[:-1] * sg[1:] < 0)[0]
        qz = None
        if ch.size:
            i = ch[0]
            qq = np.concatenate([[0.0], qs])
            gg = np.concatenate([[G0], G])
            qz = float(qq[i] - gg[i] * (qq[i + 1] - qq[i]) / (gg[i + 1] - gg[i]))
        li = bool(lhs < 0)
        rowB = dict(M=M, name=name, int0M=float(lhs), local_li=li, G0=G0, Gmin=float(G.min()),
                    q_at_min_over_4M=float(qs[np.argmin(G)] / (4 * M)), first_zero_over_4M=(qz / (4 * M) if qz else None),
                    neg_somewhere=bool(min(G0, G.min()) < 0))
        res['A'].append(dict(M=M, name=name, lhs=float(lhs), rhs=float(rhs), rel=rel))
        res['B'].append(rowB)
        log(f'  M={M:<7g} {name:48s} lhs {float(lhs):+.6e} rhs {float(rhs):+.6e} rel {rel:.1e} | int0M<0: {li!s:5s} '
            f'G(0) {G0:+.3e} min G {G.min():+.3e} at q/4M={rowB["q_at_min_over_4M"]:.3f} '
            f'first zero q/4M={(f"{qz / (4 * M):.4f}" if qz else "none")}')
okA = all(r['rel'] < 1e-12 for r in res['A'])
okB = all(r['neg_somewhere'] for r in res['B']) and all(r['first_zero_over_4M'] is not None and
                                                        0 < r['first_zero_over_4M'] < 1 for r in res['B'] if r['local_li'])
log(f'[{"PASS" if okA else "FAIL"}] (A) identity to < 1e-12 (relative to M max|f| on [0,M]) for all {len(res["A"])} cases '
    f'(max {max(r["rel"] for r in res["A"]):.1e})')
log(f'[{"PASS" if okB else "FAIL"}] (B) partner kernel negative somewhere on [0,4M] in {sum(r["neg_somewhere"] for r in res["B"])}'
    f'/{len(res["B"])}; every locally Li case has a zero in (0,4M): '
    f'{sum(1 for r in res["B"] if r["local_li"])} Li cases')

# ------------------------------------------------------------------------------------------- (C) LP in a hat basis
log('')
log('(C) LP: f on [0,1] (M = 1, scale-free) = sum_i c_i hat_i, N hats; constraints int_0^1 f = -1 (local Li),')
log('    q pi_H(q) - 2 int f >= -delta at 400 q in (0, 4]; |c_i| <= 1e4; minimise delta.')


def hat_piH_matrix(N, qs):
    """A[j, i] = pi_H[hat_i](q_j) exactly (piecewise linear f: integrate in v with the Abel kernel numerically)."""
    nodes = np.linspace(0, 1, N + 1)
    h = nodes[1] - nodes[0]
    A = np.zeros((qs.size, N + 1))
    # pi_H(4s) = (1/2s) int_0^s f(v) (1 - v/s)^{-1/2} dv;  q = 4s
    for j, q in enumerate(qs):
        s = q / 4
        for i in range(N + 1):
            lo, hi = max(nodes[i] - h, 0.0), min(nodes[i] + h, s)
            if hi <= lo:
                continue
            hat = lambda v, i=i: max(0.0, 1 - abs(v - nodes[i]) / h)
            # weight (1 - v/s)^{-1/2} singular at v = s: use quad with alg weight
            if hi < s:
                val = quad(lambda v: hat(v) / np.sqrt(1 - v / s), lo, hi, limit=200)[0]
            else:
                val = quad(lambda v: hat(v), lo, s, weight='alg', wvar=(0, -0.5), limit=200)[0] * np.sqrt(s)
            A[j, i] = val / (2 * s)
    integ = np.full(N + 1, h)
    integ[0] = integ[-1] = h / 2
    return A, integ


for N in (40, 120):
    qs = np.linspace(4 / 400, 4, 400)
    A, integ = hat_piH_matrix(N, qs)
    nc = N + 1
    # variables: c (nc), delta (1).  minimise delta
    cobj = np.zeros(nc + 1)
    cobj[-1] = 1.0
    # -(q A c - 2 integ.c) - delta <= 0
    Aub = np.hstack([-(qs[:, None] * A - 2 * integ[None, :]), -np.ones((qs.size, 1))])
    bub = np.zeros(qs.size)
    Aeq = np.hstack([integ[None, :], [[0.0]]])
    beq = np.array([-1.0])
    bounds = [(-1e4, 1e4)] * nc + [(None, None)]
    lp = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
    dmin = float(lp.x[-1]) if lp.success else None
    # feasibility with delta = 0
    lp0 = linprog(np.zeros(nc), A_ub=Aub[:, :-1], b_ub=bub, A_eq=Aeq[:, :-1], b_eq=beq, bounds=[(-1e4, 1e4)] * nc,
                  method='highs')
    res['C'][f'N={N}'] = dict(delta_min=dmin, feasible_delta0=bool(lp0.status == 0), status0=int(lp0.status),
                              msg0=lp0.message)
    log(f'  N = {N:3d}: min delta = {dmin:.4e} (> 0: every such f has a negative partner kernel); '
        f'delta = 0 LP status {lp0.status} ({lp0.message[:40]})')
log('  (By the theorem the infimum of delta is 0 but is not attained: Phi can sit just below its arcsine average on')
log('   most of (0, M].  So the lock is qualitative: the ghost can be made shallow, not removed.)')

# ------------------------------------------------------------------------------------------- (D) hypothesis sharpness
log('')
log('(D) sharpness: S = Tr_R f(D^2) + lam_extra * [-tr (HH^dag)^2] + multiplier, f = e^-u, M = 1e-2 (Lambda = 1).')
c = 8 / (16 * np.pi ** 2)            # density per Takagi value (two eigenvalues +-sigma, 4 spinor components)
M = 1e-2
Fv = lambda m: np.exp(-m)            # F(m) = int_m^inf (v-m) e^-v dv = e^-m
lam_thr = None


def Vtot(mv, lam):
    return c * np.sum(Fv(mv)) - lam * np.sum(mv ** 2)


# global fixed-norm minimum on the simplex: 400 starts, SLSQP, plus reference points
def li_global(lam, nstart=400, seed=7):
    rng = np.random.default_rng(seed)
    V1 = Vtot(np.array([M] + [0.0] * 7), lam)
    best = np.inf
    for _ in range(nstart):
        x0 = rng.dirichlet(np.ones(8) * rng.uniform(0.2, 3)) * M
        r = minimize(lambda x: Vtot(np.abs(x), lam), x0, method='SLSQP',
                     constraints=[dict(type='eq', fun=lambda x: np.sum(np.abs(x)) - M)], options=dict(ftol=1e-16, maxiter=500))
        xs = np.abs(r.x) / np.sum(np.abs(r.x)) * M
        if np.max(xs) < M * (1 - 1e-6):
            best = min(best, Vtot(xs, lam) - V1)
    for conf in ([M / 8] * 8, [M / 2] * 2, [M * 0.999, M * 0.001]):
        best = min(best, Vtot(np.array(conf + [0.0] * (8 - len(conf))), lam) - V1)
    return best


lam = c * 1.0                          # threshold ~ c f(0)/2 = c/2; take twice it
gmin = li_global(lam)
mu0 = c * np.exp(-M) + 2 * lam * M     # stationarity: d/dm [c F(m) - lam m^2 + mu0 m] = 0 at m = M
qs = np.concatenate([[0.0], np.geomspace(1e-6, 10, 2000)])
pih = np.array([quad(lambda x: np.exp(-x * (1 - x) * q), 0, 1)[0] for q in qs])
GP = c * (qs * pih) + 2 * (c * (-1.0) + mu0)  # = c[q pi_H] + 2[V1'(0) + mu0],  V1'(0) = c F'(0) = -c
GP_formula = c * (qs * pih - 2 * (1 - np.exp(-M))) + 4 * lam * M
res['D'] = dict(lam_over_c=1.0, li_global_margin=float(gmin), GP_min=float(GP.min()), GP0=float(GP[0]),
                formula_dev=float(np.max(np.abs(GP - GP_formula))))
log(f'  lam = c: Li global margin min_{{non-rank-one}} V - V(rank one) = {gmin:+.3e} (> 0: rank one is the fixed-norm min);')
log(f'  partner kernel min over q in [0,10] = {GP.min():+.4e} at q = {qs[np.argmin(GP)]:.2e} (> 0: healthy); G_P(0) = {GP[0]:+.3e}')
log('  => the partner lock needs the H-dependence (beyond functions of tr HH^dag) to come from the SAME f_R as the form')
log('     factor; a declared extra single trace removes it (and is model-building, cf. RS prop:shapes).')

# ------------------------------------------------------------------------------------------- (E) radial mode
log('')
log('(E) radial direction: radius fixed by g(t), t = tr HH^dag; second variation along dH (real, unit) at H0 = s nu nu^T:')
log('    d^2/de^2 g(t(e)) = g\'(t0) * 2||dH||^2 + g\'\'(t0) * (2 Re tr H0 dH^dag)^2  -> the g\'\' term is nonzero only for')
log('    dH parallel to H0 (radial); for partners, Goldstones and the nu-d modes Re tr H0 dH^dag = 0.')
s = np.sqrt(M)
H0 = np.zeros((8, 8))
H0[0, 0] = s
rng = np.random.default_rng(3)
vals = {}
for nm in ('radial', 'partner', 'nu-d'):
    dH = np.zeros((8, 8), complex)
    if nm == 'radial':
        dH[0, 0] = 1
    elif nm == 'partner':
        X = rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7))
        dH[1:, 1:] = (X + X.T) / np.linalg.norm(X + X.T)
    else:
        dH[0, 5] = dH[5, 0] = 1 / np.sqrt(2)
    g2coef = (2 * np.real(np.trace(H0 @ dH.conj().T))) ** 2
    vals[nm] = float(g2coef)
res['E'] = vals
log(f'    coefficient of g\'\' : radial {vals["radial"]:.3e}, partner {vals["partner"]:.1e}, nu-d {vals["nu-d"]:.1e}')
log('    So "any radius-fixing function of tr HH^dag gives the same quadratic form" is true for the 71 non-radial')
log('    directions (the partners included) and false for the radial mode, whose q = 0 value gets 4 M g\'\'(M) per unit.')

with open(os.path.join(HERE, 'ref_psc_lock_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
with open(os.path.join(HERE, 'ref_psc_lock.json'), 'w') as fh:
    json.dump(res, fh, indent=1, default=str)
