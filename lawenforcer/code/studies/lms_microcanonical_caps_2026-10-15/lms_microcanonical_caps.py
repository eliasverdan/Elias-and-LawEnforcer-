"""Microcanonical de Sitter caps: is the 15 Oct cap mismatch an ensemble effect? (15 Oct 2026)

Follow-up to ../lms_positive_lambda_2026-10-15 (NOTE.md Sec. 4.3). The radial engine of that folder (Reduction,
Domain, Sector, background, analyze, ...) is imported unchanged; this script adds microcanonical boundary data.
Run
    python lms_microcanonical_caps.py            (all sections)
    python lms_microcanonical_caps.py D V C      (D derivation, V black-hole validation, C caps)
Every check prints PASS or FAIL and a tag: [symbolic], [exact], [numerical].

Conventions are those of the 15 Oct script (32 pi G = 1; Omega_{n-2} and the tau-period divided out; alpha = 2 lam;
LMS gauge term, physical modes = eigenvalues of (Hess + beta K, N) that do not move with beta; LMS count = number of
physical eigenvalues with Re mu < 0; index Delta_I = #(mu<0, N>0) - #(mu<0, N<0) - n_-(W)).

One quadratic form, four ensembles (static spherical sector, h = a f dtau^2 + b dr^2/f + c r^2 dOmega^2):
  V   = {smooth h: a = b at the horizon, c = 0 at the wall, P^dag h = 0 at the wall};  a(R) and c(r_h) free.
  Q_V = Hess_bulk + W,  Hess_bulk = 2 int sqrt(g) h.E(h) (the 15 Oct form),
        W = s_n (n-2) R^(n-3) f(R) a(R) [b(R) - R c'(R)]     (s_n = +1 wall above the region, -1 below: caps).
  Q_V is the Hessian of J = I - E beta (I = EH + GHY, E the background Brown-York energy, beta the wall period):
  W = B - E d2beta, where B is the GHY-type wall term of the plain second variation (D1) and d2beta = -beta a^2/4.
  can : V + a(R) = 0           (Dirichlet: fixed beta; reproduces the 15 Oct problem exactly, W drops out)
  mic : V + c(r_h) = 0         (Marolf-Santos arXiv:2202.12360: fixed off-shell energy H = fixed horizon area at
                                first order, period free; Q_V restricted = their constrained Hessian beta d2H)
  by  : V + b(R) = R c'(R)     (Brown-York microcanonical: fixed quasilocal energy density, delta k = 0)
  Variant 'B' (wall term B instead of W) is the plain second variation in the chart linear in g_tautau; MS's printed
  eq. (4.3) has the bracket [a + b - r0 c'] of B (the printed term is linear in the fields, a typo).
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import scipy.linalg as sla
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as E          # noqa: E402  (the 15 Oct engine, imported unchanged)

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


r = E.r
INF = 1e9           # |mu| above this: set aside and reported. Away from alpha = -1 these are the UV top of the spectrum
                    # (all Re mu > 0, number grows with N, present in every ensemble). At alpha = -1 one of them is the
                    # microcanonical constraint mode, whose DeWitt norm vanishes there: mu ~ -10^12..10^14, growing with N.

# =============================================================================================== engine extension


def build(sec, dom, alpha, Lam, fnum, ens, hor_end, wall_end, wall_term='W'):
    lam = alpha / 2
    fv = (fnum[0](dom.rq), fnum[1](dom.rq), fnum[2](dom.rq))
    nf, ng, n, N1 = sec.nf, sec.ng, sec.n, dom.N + 1
    M = {key: sec._assemble(dom, key, nf, [0] * nf, fv, lam, Lam) for key in ('hess', 'norm', 'gauge')}
    M['G'] = sec._assemble(dom, 'G', ng, [0] * ng, fv, lam, Lam)
    M['W'] = sec._assemble(dom, 'W', ng, [0] * ng, fv, lam, Lam)

    def e(k, p, end, coef=1.0, nfield=nf):
        v = np.zeros(nfield * N1)
        v[k * N1:(k + 1) * N1] = coef * dom.endpoint(0, end)[p]
        return v
    rw = dom.r1 if wall_end == 0 else dom.r2
    fw = (fnum[0](rw), fnum[1](rw), fnum[2](rw))
    sn = 1.0 if wall_end == 1 else -1.0
    ea = e(0, 0, wall_end)
    ek = e(1, 0, wall_end) - rw * e(2, 1, wall_end)                       # b(R) - R c'(R)  (proportional to delta k)
    cw = sn * (n - 2) * rw ** (n - 3) * fw[0]
    M['hess'] = M['hess'] + cw * 0.5 * (np.outer(ea, ek) + np.outer(ek, ea))
    if wall_term == 'B':
        M['hess'] = M['hess'] + cw * np.outer(ea, ea)
    rows = [e(0, 0, hor_end) - e(1, 0, hor_end), e(2, 0, wall_end)]      # a = b at the horizon; c(R) = 0
    for comp in sec.gbc:                                                  # LMS: P^dag h = 0 at the wall
        row = np.zeros(nf * N1)
        for (k, p, fn) in comp:
            row += e(k, p, wall_end, float(fn(rw, fw[0], fw[1], fw[2], lam, Lam)))
        rows.append(row)
    if ens == 'can':
        rows.append(e(0, 0, wall_end))
    elif ens == 'mic':
        rows.append(e(2, 0, hor_end))
    elif ens == 'by':
        rows.append(ek)
    elif ens != 'V':
        raise ValueError(ens)
    M['C'] = np.array(rows)
    M['Cg'] = np.array([e(k, 0, wall_end, nfield=ng) for k in range(ng)])   # gauge parameters vanish at the wall
    return M


def analyze_mc(M, betas=(1.0, 2.7, 6.1), tol=1e-3, keep_vectors=False):
    """As the 15 Oct analyze, with three gauge parameters, a looser match (the slice/gauge split of the 'mic' space
    converges like N^-3) and the infinite eigenvalues of a singular pencil set aside."""
    Z = sla.null_space(M['C'])
    Hr, Nr, Kr = Z.T @ M['hess'] @ Z, Z.T @ M['norm'] @ Z, Z.T @ M['gauge'] @ Z
    w1, V1 = sla.eig(Hr + betas[0] * Kr, Nr)
    ws = [sla.eig(Hr + b * Kr, Nr, right=False) for b in betas[1:]]
    ws = [w[np.isfinite(w)] for w in ws]
    phys, inf = [], []
    for k, w in enumerate(w1):
        if not np.isfinite(w):
            continue
        if all(np.min(np.abs(w2 - w)) / max(1.0, abs(w)) < tol for w2 in ws):
            if abs(w) > INF:
                inf.append(w)
                continue
            v = V1[:, k]
            if abs(w.imag) > 1e-7 * max(1.0, abs(w)):
                ns, vec = 0, None
            else:
                vr = np.real(v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))])))
                ns = int(np.sign(vr @ Nr @ vr))
                vec = Z @ vr if keep_vectors else None
            phys.append(dict(mu=w, ns=ns, vec=vec))
    phys.sort(key=lambda m: m['mu'].real)
    Zg = sla.null_space(M['Cg'])
    gev = sla.eigh(Zg.T @ M['G'] @ Zg, Zg.T @ M['W'] @ Zg, eigvals_only=True)
    return dict(phys=phys, gev=gev, nW=int(np.sum(gev < 0)), n_inf=len(inf), inf_neg=sum(1 for w in inf if w.real < 0),
                inf=inf, dimZ=Z.shape[1])


_SEC = {}


def run(n, geom, alpha, rh, wall, ens, N=120, s=-1, ell=1.0, wall_term='W', tol=1e-3, grid=None, keep_vectors=False):
    """geom 'b': region [r_h, wall] (horizon inside), 'c': [wall, r_c] (cosmological cap). f = 1 + s r^2/ell^2 - mu/r^(n-3)
    with the horizon at rh."""
    if n not in _SEC:
        _SEC[n] = E.sector(n, 'sph')
    sec = _SEC[n]
    mu = rh ** (n - 3) * (1 + s * rh ** 2 / ell ** 2)
    fnum, Lam = E.background(n, s, mu, ell)
    if geom == 'c':
        dom = E.Domain(wall, rh, N, kind=grid or 'log', nq=3 * N + 40)
        M = build(sec, dom, alpha, Lam, fnum, ens, 1, 0, wall_term)
    else:
        dom = E.Domain(rh, wall, N, kind=grid or 'r', nq=3 * N + 40)
        M = build(sec, dom, alpha, Lam, fnum, ens, 0, 1, wall_term)
    return analyze_mc(M, tol=tol, keep_vectors=keep_vectors), dom, fnum, Lam


def marginal(res, res_lo, thresh=0.05):
    """Physical modes with |mu| < thresh whose magnitude shrinks by more than 1.5x from the lower resolution
    (mu ~ 1/N^2): the boundary-layer spike at the horizon tip (see NOTE Sec. 3.3)."""
    out = []
    for m in res['phys']:
        if m['ns'] == 0 or abs(m['mu']) >= thresh:
            continue
        lo = [x['mu'] for x in res_lo['phys'] if x['ns'] == m['ns'] and abs(x['mu']) < 4 * thresh]
        if lo and min(abs(x) for x in lo) > 1.5 * abs(m['mu']):
            out.append(m)
    return out


def counts(res, skip=()):
    ids = {id(m) for m in skip}
    neg = [m for m in res['phys'] if m['mu'].real < 0 and id(m) not in ids]
    delta = sum(1 for m in neg if m['ns'] > 0) - sum(1 for m in neg if m['ns'] < 0) - res['nW']
    return len(neg), delta, neg


def run2(n, geom, alpha, rh, wall, ens, N=120, Nlo=80, **kw):
    """LMS count and index of all physical modes (the marginal spike counted by its sign at finite N; infinite
    eigenvalues excluded), the negative modes, and the spike list (W only, from a second resolution)."""
    res, *_ = run(n, geom, alpha, rh, wall, ens, N=N, **kw)
    if ens in ('mic',) and kw.get('wall_term', 'W') == 'W':
        lo, *_ = run(n, geom, alpha, rh, wall, ens, N=Nlo, **kw)
        sp_ = marginal(res, lo)
    else:
        sp_ = []
    cnt, idx, neg = counts(res)
    return res, cnt, idx, neg, sp_


def fmt(ms, k=4):
    return E.fmt(ms, k)


def fneg(neg):
    return '[' + ' '.join(('(%.4g%+.3gi)' % (m['mu'].real, m['mu'].imag)) if m['ns'] == 0 else
                          ('%.4g%s' % (m['mu'].real, '+' if m['ns'] > 0 else '-')) for m in neg) + ']'


# =============================================================================================== D: derivation


eps = sp.Symbol('eps')


def ricci_scalar_FGH(n):
    Fs, Gs, Hs = [sp.Function(s_)(r) for s_ in ('F', 'G', 'H')]
    th, gs = E.sphere_coords(n - 2)
    X = [E.tau, r] + th
    g = sp.diag(*([Fs, Gs] + [Hs ** 2 * s_ for s_ in gs]))
    G0 = E.christoffel(g, X)
    Ric = E.ricci(G0, None, X, n)
    gi = g.inv()
    return sp.simplify(sum(gi[a, b] * Ric[a, b] for a in range(n) for b in range(n))), Fs, Gs, Hs


_RS = {}


def exact_variations(n, fexpr, Lam, r1, r2, wall_end, a, b, c):
    """Exact first and second epsilon-derivatives of I[g + eps h] = EH + GHY for g = diag(f, 1/f, r^2 Omega),
    h = (a f, b/f, c r^2 Omega), integrated over [r1, r2] (engine units), against the engine's forms."""
    if n not in _RS:
        _RS[n] = ricci_scalar_FGH(n)
    Rsc, Fs, Gs, Hs = _RS[n]
    k = n - 2
    sn = 1 if wall_end == 1 else -1
    Rw = r2 if wall_end == 1 else r1
    F = fexpr * (1 + eps * a)
    G = (1 + eps * b) / fexpr
    H = r * sp.sqrt(1 + eps * c)
    Rsub = Rsc
    for (S, X_) in ((Fs, F), (Gs, G), (Hs, H)):
        Rsub = Rsub.subs({sp.Derivative(S, (r, 2)): sp.diff(X_, r, 2)}).subs({sp.Derivative(S, r): sp.diff(X_, r)}).subs({S: X_})
    dens = -2 * sp.sqrt(F * G) * H ** k * (Rsub - 2 * Lam)                       # -(1/16 pi G) sqrt(g)(R - 2 Lam)
    ghy = -4 * sn * sp.sqrt(F) * H ** k / sp.sqrt(G) * (sp.diff(F, r) / (2 * F) + k * sp.diff(H, r) / H)
    out = {}
    for order in (1, 2):
        dd = sp.diff(dens, eps, order).subs(eps, 0)
        dg = sp.diff(ghy, eps, order).subs(eps, 0).subs(r, Rw)
        out[order] = mp.quad(sp.lambdify(r, dd, 'mpmath'), [r1, (r1 + r2) / 2, r2]) + sp.N(dg, 40)
    Fm = E.spherical_forms(n)
    funcs = [a, b, c]
    bulk = mp.mpf(0)
    for (i, p, j, q, coef) in Fm['hess']:
        cc = coef.subs(sp.Derivative(E.fF(r), (r, 2)), sp.diff(fexpr, r, 2)).subs(
            sp.Derivative(E.fF(r), r), sp.diff(fexpr, r)).subs(E.fF(r), fexpr).subs(E.Lam_s, Lam)
        bulk += mp.quad(sp.lambdify(r, cc * sp.diff(funcs[i], r, p) * sp.diff(funcs[j], r, q), 'mpmath'),
                        [r1, (r1 + r2) / 2, r2])
    fw = fexpr.subs(r, Rw)
    aw, bw, cpw = a.subs(r, Rw), b.subs(r, Rw), sp.diff(c, r).subs(r, Rw)
    B = sp.N(sn * (n - 2) * Rw ** (n - 3) * fw * aw * (aw + bw - Rw * cpw), 40)
    first = sp.N(-2 * sn * (n - 2) * Rw ** (n - 3) * fw * aw, 40)               # E_BY * dbeta in engine units
    return out[1], first, out[2], bulk + B


def wall_form(n, sigma):
    """Integrate the F'' terms of Hess_bulk by parts; return the derivative part of the total wall form (with W),
    the value-only wall form and the natural boundary condition for a free a(R) (all at c(R) = 0)."""
    Fm = E.spherical_forms(n)
    f = E.fF(r)
    V = sp.symbols('a b c')
    D = sp.symbols('ap bp cp')
    bdy, L1 = 0, 0
    for (i, p, j, q, coef) in Fm['hess']:
        if p == 2 or q == 2:
            if q == 2:
                i, p, j, q = j, q, i, p
            assert q == 0
            bdy += sigma * coef * D[i] * V[j]
            L1 += -(sp.diff(coef, r) * V[j] + coef * D[j]) * D[i]
        else:
            L1 += coef * (D[i] if p == 1 else V[i]) * (D[j] if q == 1 else V[j])
    Wt = sigma * (n - 2) * r ** (n - 3) * f * V[0] * (V[1] - r * D[2])
    tot = sp.expand((bdy + Wt).subs(V[2], 0))
    deriv = sp.simplify(sum(sp.diff(tot, d_) for d_ in D))
    nat = sp.factor(sp.simplify((sigma * sp.diff(L1, D[0]) + sp.diff(tot, V[0])).subs(V[2], 0)))
    return deriv, sp.factor(tot), nat, V, D, f


def run_D():
    section("D", "The microcanonical Hessian: wall terms from the exact action, off-shell first law, natural conditions")
    R3 = sp.Rational
    cases = []
    Rw = R3(2, 5)                                   # n = 4 de Sitter cap, region [R, 1]
    a = 1 + R3(1, 3) * r - R3(2, 7) * r ** 2
    cases.append(("n=4 dS cap [2/5,1]", 4, 1 - r ** 2, 3, Rw, sp.Integer(1), 0, a,
                  a + (1 - r) * (R3(3, 5) - R3(1, 2) * r), (r - Rw) * (R3(1, 2) + R3(2, 3) * r)))
    Rw = R3(5, 2)                                   # n = 4 Schwarzschild, region [1, R]
    a = R3(1, 2) - R3(1, 3) * r + R3(1, 9) * r ** 2
    cases.append(("n=4 Schwarzschild [1,5/2]", 4, 1 - 1 / r, 0, sp.Integer(1), Rw, 1, a,
                  a + (r - 1) * (R3(2, 3) + R3(1, 5) * r), (r - Rw) * (R3(1, 4) - R3(1, 7) * r)))
    Rw = R3(1, 3)                                   # n = 5 de Sitter cap
    a = R3(2, 3) - R3(1, 4) * r + R3(1, 2) * r ** 3
    cases.append(("n=5 dS cap [1/3,1]", 5, 1 - r ** 2, 6, Rw, sp.Integer(1), 0, a,
                  a + (1 - r) * (R3(1, 2) + r ** 2), (r - Rw) * (1 - R3(1, 3) * r)))
    ok1, ok2, rows1, rows2 = True, True, [], []
    for (lab, n, fx, Lam, r1, r2, we, a, b, c) in cases:
        d1, first, d2, eng = exact_variations(n, fx, Lam, r1, r2, we, a, b, c)
        e2, e1 = abs(d2 - eng) / max(1, abs(d2)), abs(d1 - first) / max(1, abs(d1))
        ok1 &= e2 < mp.mpf('1e-30')
        ok2 &= e1 < mp.mpf('1e-30')
        rows1.append(f"{lab}: {mp.nstr(d2, 16)} vs {mp.nstr(eng, 16)} (rel {mp.nstr(e2, 2)})")
        rows2.append(f"{lab}: {mp.nstr(d1, 16)} vs {mp.nstr(first, 16)}")
    report("D1 the exact second variation of EH + GHY along g + eps h (smooth h, a = b at the horizon, c(R) = 0, a(R) "
           "and c(r_h) free) equals Hess_bulk + B, B = s_n (n-2) R^(n-3) f a (a + b - R c') at the wall (engine units) "
           "[numerical, mpmath 40 digits, rel tol 1e-30]", ok1, "; ".join(rows1))
    report("D2 off-shell first law: the exact first variation is E_BY dbeta = -2 s_n (n-2) R^(n-3) f a(R) for these "
           "off-shell perturbations, whatever c(r_h): the horizon-area variation drops out (dA/4G = beta dH), so J = "
           "I - E beta is stationary on V and Q_V = Hess_bulk + B - E d2beta = Hess_bulk + W is its Hessian "
           "[numerical, mpmath 40 digits]", ok2, "; ".join(rows2))
    ok, rows = True, []
    for n in (4, 5):
        for sigma in (1, -1):
            deriv, tot, nat, V, D, f = wall_form(n, sigma)
            ok &= deriv == 0
            ok &= sp.simplify(tot - sigma * (n - 2) * r ** (n - 3) * f * V[0] * V[1]) == 0
            ok &= sp.simplify(nat + 2 * sigma * (n - 2) * r ** (n - 3) * f * (r * D[2] - V[1])) == 0
            rows.append(f"n={n} s_n={sigma:+d}: wall form {tot}, natural BC {nat} = 0")
    report("D3 with W the second-derivative terms integrate by parts to a wall form with no derivatives, "
           "s_n (n-2) R^(n-3) f a b; the natural condition for a free wall period is b = R c', i.e. delta k = 0 = "
           "delta E_BY. So the Brown-York microcanonical condition is the natural boundary condition of the free-beta "
           "problem V, and the 'by' ensemble has V's spectrum (V2) [symbolic]", ok, "; ".join(rows))


# =============================================================================================== V: black holes

BH = [('flat', 0, 1.0), ('AdS y+=1', 1, 1.0), ('AdS y+=0.3', 1, 1 / 0.3)]


def run_V():
    section("V", "Validation on Lambda <= 0 black holes in cavities (Marolf-Santos 2202.12360: microcanonical L positive)")
    # V1 regression
    ok, rows = True, []
    for (geom, s, rh, R, al) in (('c', -1, 1.0, 0.3, -1.0), ('b', -1, 0.3, 0.6, -0.8), ('b', 0, 1.0, 2.0, -1.0)):
        old, *_ = E.run_case(4, 'sph', geom, al, rh, R, N=36, s=s)
        new, *_ = run(4, geom, al, rh, R, 'can', N=36, s=s, tol=1e-6)
        x = np.array(sorted(m['mu'].real for m in old['phys']))[:10]
        y = np.array(sorted(m['mu'].real for m in new['phys']))[:10]
        d = float(np.max(np.abs(x - y) / np.maximum(1, np.abs(x))))
        ok &= d < 1e-8 and old['n_lms'] == counts(new)[0] and old['delta'] == counts(new)[1]
        rows.append(f"{geom} s={s} R={R} alpha={al}: {d:.1e}")
    report("V1 the 'can' ensemble (V + a(R) = 0) reproduces the 15 Oct engine: lowest ten physical eigenvalues, LMS "
           "count and index [numerical, rel tol 1e-8]", ok, "; ".join(rows))
    # V2 Brown-York = V
    ok, rows = True, []
    for (geom, s, ell, rh, w, al) in (('b', 0, 1.0, 1.0, 2.0, -1.0), ('b', 1, 1.0, 1.0, 3.0, -0.6),
                                      ('c', -1, 1.0, 1.0, 0.5, -1.3), ('c', -1, 1.0, 1.0, 0.3, -0.6)):
        rv, *_ = run(4, geom, al, rh, w, 'V', N=80, s=s, ell=ell)
        rb, *_ = run(4, geom, al, rh, w, 'by', N=80, s=s, ell=ell)
        xv = np.array([m['mu'] for m in rv['phys']][:8])                 # lowest 8 by real part
        xb = np.array([m['mu'] for m in rb['phys']])
        d = float(max(np.min(np.abs(xb - z)) / max(1.0, abs(z)) for z in xv))   # nearest-neighbour match
        ok &= d < 1e-6
        rows.append(f"{geom} wall={w} alpha={al}: {d:.1e}")
    report("V2 imposing the Brown-York condition b(R) = R c'(R) leaves the physical spectrum of V unchanged (it is V's "
           "natural boundary condition, D3): the fixed-quasilocal-energy ensemble IS the free-period problem "
           "[numerical, rel tol 1e-6, lowest 8 eigenvalues]", ok, "; ".join(rows))
    # V3 Brown-York microcanonical black holes: one negative mode in every cavity; V4 bordered relation
    ok3, ok4, rows = True, True, []
    for n in (4, 5):
        for (lab, s, ell) in BH[:2]:
            for y0 in (1.2, 1.6, 2.0, 3.0, 6.0, 12.0):           # away from the York points y0 = 1.5 (n=4), sqrt 2 (n=5)
                rc, *_ = run(n, 'b', -1.0, 1.0, y0, 'can', N=60, s=s, ell=ell)
                rv, *_ = run(n, 'b', -1.0, 1.0, y0, 'V', N=60, s=s, ell=ell)
                cc, ci, _ = counts(rc)
                vc, vi, vneg = counts(rv)
                d2 = E.d2I(n, s, 'b', 1.0, y0) if s == 0 else None
                ok3 &= vc == 1 and vi == 1 and vneg[0]['ns'] == 1
                # thermodynamics (canonical): one negative mode iff C < 0; bordered relation Delta(V)-Delta(can) = [C>0]
                Cpos = (ci == 0)
                ok4 &= (vi - ci) == (1 if Cpos else 0) and ci == cc
                rows.append(f"n{n} {lab} y0={y0}: can {cc}/{ci}, V=BY {vc}/{vi}")
    report("V3 Brown-York microcanonical black holes (alpha = -1, d = 4, 5, flat and AdS, y0 = 1.2..12): exactly one "
           "negative mode, real with positive norm, in every cavity. Fixing only the boundary energy does not remove "
           "the instability (Allen 1984; Marolf-Santos' motivation for fixing H instead) [numerical]", ok3)
    report("V4 bordered-Hessian relation Delta_I(V) - Delta_I(can) = [C > 0] holds for every black hole (the period "
           "direction's extremal is the on-shell family, Q_V^-1(dbeta,dbeta) = dbeta/dE) [numerical]", ok4, "; ".join(rows))
    # V5 Marolf-Santos microcanonical at alpha = -1
    okW, okB, okBlow, okspk, rows = True, True, True, True, []
    for n in (4, 5):
        for (lab, s, ell) in BH:
            for y0 in (1.2, 1.6, 2.0, 3.0, 6.0, 12.0):
                res, cnt, idx, neg, spk = run2(n, 'b', -1.0, 1.0, y0, 'mic', N=120, s=s, ell=ell, wall_term='W')
                resB, cB, iB, negB, _ = run2(n, 'b', -1.0, 1.0, y0, 'mic', N=120, s=s, ell=ell, wall_term='B')
                okW &= cnt == 0 and idx == 0
                okB &= cB == 0 and iB == 0
                low = resB['phys'][0]
                okBlow &= low['ns'] == 1 and low['mu'].real > 0 and abs(low['mu'].imag) < 1e-9
                okspk &= len(spk) == 1 and spk[0]['mu'].real > 0 and spk[0]['ns'] == 1 and spk[0] is res['phys'][0]
                rows.append(f"n{n} {lab} y0={y0}: W {cnt}/{idx}, lowest W {fmt(res['phys'], 2)}; B {cB}/{iB}, "
                            f"lowest B {fmt(resB['phys'], 1)}")
    report("V5 Marolf-Santos microcanonical ensemble (fixed horizon area, free period) at their DeWitt-(-1) value "
           "alpha = -1: no LMS-negative mode and Delta_I = 0 for d = 4, 5, flat and AdS (y+ = 1, 0.3), y0 = 1.2..12, "
           "with the invariant wall term W [numerical, N = 120]", okW, "; ".join(rows))
    report("V5b ... and with MS's printed (plain) wall term B: no LMS-negative mode, and the lowest mode is real, "
           "positive, with positive norm, as in MS Figs. 2-3 [numerical]", okB and okBlow)
    report("V5c with W the lowest physical mode is a boundary-layer spike at the horizon tip, real, positive, positive "
           "norm, with mu falling like 1/N^2 (N = 80 -> 120): the smooth shadow of the exact zero mode 'change beta at "
           "fixed g~' (a conical metric, the direction MS integrate out first; the reduced microcanonical action is "
           "degenerate along it). With B the same branch is lifted to MS's lowest real mode [numerical]", okspk)
    # V6 away from alpha = -1: one constraint mode
    ok, rows, tipfit, tipfar = True, [], [], []
    for al in (-0.6, -0.8, -0.9, -0.97, -1.03, -1.1, -1.3):
        lam = al / 2
        for (lab, s, ell, y0s, fp) in (('flat', 0, 1.0, (3.0, 6.0), 1.0), ('AdS y+=1', 1, 1.0, (4.0, 6.0), 4.0)):
            for y0 in y0s:
                res, cnt, idx, neg, spk = run2(4, 'b', al, 1.0, y0, 'mic', N=120, s=s, ell=ell)
                sgn = 1 if 1 + 2 * lam > 0 else -1
                ok &= cnt == 1 and idx == sgn and all(m['ns'] == sgn for m in neg)
                rows.append(f"a{al} {lab} y0={y0}: {cnt}/{idx} {fneg(neg)}")
                if sgn > 0 and y0 == 6.0:
                    (tipfit if abs(1 + 2 * lam) <= 0.1 + 1e-9 else tipfar).append(
                        (al, lab, neg[0]['mu'].real * (1 + 2 * lam) / fp))
    ok &= all(-2.1 < x[2] < -1.99 for x in tipfit)
    report("V6 away from alpha = -1 every microcanonical black hole has exactly one LMS-negative mode, with norm sign "
           "sign(1 + 2 lam), so the index is +1 / -1 on the two sides. For alpha > -1 it is a tip mode with "
           "mu (1 + 2 lam)/f'(r_h) -> -2 as alpha -> -1 (in (-2.1, -1.99) for |1 + 2 lam| <= 0.1); for alpha < -1 a "
           "wall mode. So MS's microcanonical stability is specific to alpha = -1, where both constraint directions "
           "are DeWitt-null (C2b, C3) [numerical]", ok,
           "; ".join(rows) + f"; tip fits near -1 {[('%.2f' % a, l, '%.3f' % x) for a, l, x in tipfit]}, "
           f"further out {[('%.2f' % a, l, '%.3f' % x) for a, l, x in tipfar]}")


# =============================================================================================== C: caps

RS = (0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
TABLE_15OCT = {-0.6: [2, 2, 2, 2, 2, 2, 0, 0, 0, 0], -1.0: [2, 2, 2, 2, 2, 2, 0, 0, 0, 0],
               -1.3: [2, 2, 2, 2, 2, 2, 0, 0, 0, 0]}


def run_C():
    section("C", "Pure de Sitter caps (d = 4, r_c = 1, wall at R): canonical versus microcanonical")
    # C1 canonical regression of the 15 Oct table
    ok, rows = True, []
    for al, ref in TABLE_15OCT.items():
        got = []
        for R, rf in zip(RS, ref):
            res, *_ = run(4, 'c', al, 1.0, R, 'can', N=60 if R < 0.05 else 36, tol=1e-6)
            cnt, idx, _ = counts(res)
            got.append(f"{cnt}/{idx}")
            ok &= cnt == rf and idx == 0
        rows.append(f"alpha={al}: " + " ".join(got))
    report("C1 canonical caps (Dirichlet wall) with the extended engine: the 15 Oct table (NOTE Sec. 4.3) is "
           "reproduced: LMS count 2 for R <= 0.5, 0 beyond, Delta_I = 0 everywhere; thermodynamics says 1 "
           "[numerical]", ok, " | ".join(rows))
    # C2 microcanonical caps at alpha = -1
    okW, okB, rows, rowsB, infs = True, True, [], [], []
    for R in RS:
        Nr = 160 if R < 0.05 else 120
        res, cnt, idx, neg, spk = run2(4, 'c', -1.0, 1.0, R, 'mic', N=Nr, Nlo=int(Nr / 1.5), wall_term='W')
        resB, cB, iB, negB, _ = run2(4, 'c', -1.0, 1.0, R, 'mic', N=Nr, wall_term='B')
        okW &= cnt == 0 and idx == 0
        okB &= cB == 0 and iB == 0
        for rr in (res, resB):
            infs += [w for w in rr['inf']]
        lowW = [m for m in res['phys'] if id(m) not in {id(x) for x in spk}][:2]
        rows.append(f"R={R}: {cnt}/{idx} low {fmt(lowW, 2)} spike {fmt(spk, 1)}")
        rowsB.append(f"R={R}: {cB}/{iB} low {fmt(resB['phys'], 2)}")
    ineg = sorted(w.real for w in infs if w.real < 0)
    report("C2 microcanonical caps (MS boundary data: cosmological-horizon area fixed, period free) at alpha = -1, the "
           "value at which MS find black holes stable (V5): no LMS-negative mode with a finite eigenvalue and "
           "Delta_I = 0 at every R = 0.02..0.9, with W and with B. Thermodynamics (one saddle per (E, R), positive "
           "microcanonical temperature, Banihashemi-Jacobson Sec. 4) expects 0. The eigenvalues with |mu| > 1e9 set "
           "aside are listed: the negative ones are the DeWitt-null wall constraint direction (C2b) [numerical, "
           "N = 120-160]", okW and okB,
           "W: " + "; ".join(rows) + " || B: " + "; ".join(rowsB) +
           f" || set aside: {len(infs)} (negative: {['%.2e' % x for x in ineg]})")
    # C2b the null constraint direction at alpha = -1: N-divergent for caps, absent for black holes
    ok, rows = True, []
    for (lab, geom, s, w) in (('cap R=0.3', 'c', -1, 0.3), ('cap R=0.9', 'c', -1, 0.9), ('BH flat y0=3', 'b', 0, 3.0),
                              ('BH AdS y0=3', 'b', 1, 3.0)):
        vals = []
        for N in (120, 160):
            res, *_ = run(4, geom, -1.0, 1.0, w, 'mic', N=N, s=s)
            vals.append(sorted(x.real for x in res['inf'] if x.real < 0))
        if geom == 'c':
            ratio = vals[1][0] / vals[0][0] if (len(vals[0]) == 1 and len(vals[1]) == 1) else None
            ok &= ratio is not None and 4.0 < ratio < 7.5           # (160/120)^6 = 5.6
            rows.append(f"{lab}: {['%.3e' % v[0] if v else '-' for v in vals]} ratio {ratio if ratio is None else round(ratio, 2)}")
        else:
            ok &= vals[0] == [] and vals[1] == []
            rows.append(f"{lab}: none")
    report("C2b at exactly alpha = -1 the two constraint directions (tip and wall, below) are DeWitt-null and the rule "
           "does not apply to them. The discretisation shows the cap's wall direction as one negative, positive-norm "
           "eigenvalue growing like N^6 (mu -> -infinity) and nothing for black holes, i.e. it sits on the alpha -> -1+ "
           "side of a degenerate point; C2 sets these aside as MS evidently do for black holes [numerical]", ok,
           "; ".join(rows))
    # C3 next to alpha = -1: one constraint mode, the same count and index as for black holes
    ok, rows, fits = True, [], {'tip': [], 'wall': []}
    for al in (-0.97, -0.99, -1.01, -1.03):
        lam = al / 2
        eps_ = 1 + 2 * lam
        sgn = 1 if eps_ > 0 else -1
        cases = [('cap', 'c', -1, R, -2.0) for R in (0.05, 0.3, 0.6, 0.9)] + \
                [('BH flat', 'b', 0, 3.0, 1.0), ('BH AdS y+=1', 'b', 1, 3.0, 4.0)]
        for (lab, geom, s, w, fp) in cases:
            Nr = 220 if (geom == 'c' and w < 0.07) else 160
            res, cnt, idx, neg, spk = run2(4, geom, al, 1.0, w, 'mic', N=Nr, Nlo=int(Nr / 1.45), s=s)
            good = cnt == 1 and idx == sgn and len(neg) == 1 and neg[0]['ns'] == sgn
            ok &= good
            if good:
                mu = neg[0]['mu'].real
                kind = 'tip' if abs(mu * eps_ / fp + 2) < 0.05 else 'wall'
                expect = 'tip' if (geom == 'b') == (eps_ > 0) else 'wall'
                ok &= kind == expect
                fits[kind].append((al, lab, w, mu * eps_ / fp if kind == 'tip' else mu * eps_ ** 2))
                rows.append(f"a{al} {lab} {w}: {cnt}/{idx} {fneg(neg)} [{kind}]")
            else:
                rows.append(f"a{al} {lab} {w}: {cnt}/{idx} {fneg(neg)} [unexpected]")
    # wall modes blow up like (1 + 2 lam)^-2: mu(0.01)/mu(0.03) close to 9 (between 7 and 13) for each geometry and side
    wl = {}
    for (al, lab, w, x) in fits['wall']:
        wl.setdefault((lab, w, al > -1), {})[round(abs(1 + al), 2)] = x / (1 + al) ** 2
    ok &= all(len(v) == 2 and 7 < v[0.01] / v[0.03] < 13 for v in wl.values())
    ok &= all(-2.03 < x[3] < -1.97 for x in fits['tip'])
    report("C3 next to alpha = -1 (alpha = -1 +- 0.01, 0.03) caps behave exactly like black holes: exactly one "
           "LMS-negative constraint mode, norm sign sign(1 + 2 lam), index +-1, nothing else. It is a tip mode with "
           "mu (1 + 2 lam)/f'(r_tip) -> -2 where f'(r_tip)(1 + 2 lam) > 0 (black holes above -1, caps below), and a "
           "wall mode growing like (1 + 2 lam)^-2 on the other side (both blow up at alpha = -1, C2b) [numerical, "
           "N = 160-220]", ok,
           "; ".join(rows) + f"; tip fits {[('%.2f' % a, l, w, '%.4f' % x) for a, l, w, x in fits['tip']]}; "
           f"wall mu(1+2lam)^2 {[('%.2f' % a, l, w, '%.4g' % x) for a, l, w, x in fits['wall']]}")
    # C4 the window
    note("C4 window scan, d = 4: entries LMS count / Delta_I. W: invariant wall term, all physical modes (the marginal "
         "spike counted by its sign at N = 120); W' : the same with the spike set aside; B: MS's printed wall term.")
    table = {}
    alphas = (-1.38, -1.3, -1.2, -1.1, -1.05, -1.0, -0.95, -0.9, -0.8, -0.7, -0.6, -0.52)
    caps = (0.05, 0.1, 0.3, 0.5, 0.7, 0.9)
    geoms = [('cap', 'c', -1, R) for R in caps] + \
            [('flat', 'b', 0, y0) for y0 in (1.2, 2.0, 3.0, 6.0)] + [('AdS1', 'b', 1, y0) for y0 in (1.5, 2.0, 4.0)]
    for al in alphas:
        rows = {'W': [], "W'": [], 'B': []}
        for (lab, geom, s, w) in geoms:
            Nw = 200 if (geom == 'c' and w < 0.07) else 120
            res, cnt, idx, neg, spk = run2(4, geom, al, 1.0, w, 'mic', N=Nw, Nlo=int(Nw / 1.5), s=s)
            c2, i2, _ = counts(res, spk)
            resB, cB, iB, negB, _ = run2(4, geom, al, 1.0, w, 'mic', N=Nw, s=s, wall_term='B')
            table[(al, lab, w)] = dict(W=(cnt, idx), Wp=(c2, i2), B=(cB, iB),
                                       negW=[(round(m['mu'].real, 4), round(m['mu'].imag, 4), m['ns']) for m in neg],
                                       spikes=[(m['mu'].real, m['ns']) for m in spk],
                                       negB=[(round(m['mu'].real, 4), round(m['mu'].imag, 4), m['ns']) for m in negB])
            rows['W'].append(f"{cnt}/{idx:+d}")
            rows["W'"].append(f"{c2}/{i2:+d}")
            rows['B'].append(f"{cB}/{iB:+d}")
        for key in ('W', "W'", 'B'):
            rw = rows[key]
            note(f"alpha={al:+.2f} {key:2s} caps R={','.join(str(x) for x in caps)}: " + " ".join(rw[:6]) +
                 " | flat y0=1.2,2,3,6: " + " ".join(rw[6:10]) + " | AdS y0=1.5,2,4: " + " ".join(rw[10:]))
    json.dump({f"{k[0]}|{k[1]}|{k[2]}": v for k, v in table.items()},
              open(os.path.join(HERE, 'window_scan.json'), 'w'), indent=0)
    sgn = lambda al: 0 if abs(al + 1) < 1e-9 else (1 if al > -1 else -1)
    keys = list(table)
    okB = all(table[k]['B'][1] == sgn(k[0]) for k in keys)
    okW = all(table[k]['W'][1] == sgn(k[0]) for k in keys)
    okWp = all(table[k]['Wp'][1] == sgn(k[0]) for k in keys if abs(k[0] + 1) <= 0.05 + 1e-9)
    okcnt = all((table[k][v][0] - abs(table[k][v][1])) % 2 == 0 and table[k][v][0] >= abs(table[k][v][1])
                for k in keys for v in ('W', 'B'))
    dev = sorted({(k[0], k[1], k[2]) for k in keys if table[k]['Wp'][1] != sgn(k[0])})
    report("C4a across the whole window, with MS's wall term B and with W (spike counted by its sign), the "
           "microcanonical index is Delta_I = sign(1 + 2 lam) for EVERY cap and EVERY black hole (0 at alpha = -1): "
           "caps and black holes are indistinguishable by the index once the horizon area is fixed [numerical]",
           okB and okW)
    report("C4b with the marginal spike set aside (W'), the same holds for |alpha + 1| <= 0.05; further out the "
           "spike carries the sign for some caps (alpha > -1, larger R) and small black-hole cavities (alpha < -1). "
           "The LMS count exceeds |Delta_I| only by index-neutral pairs (count - |Delta_I| even) [numerical]",
           okWp and okcnt, f"W' deviations (alpha, geometry, wall): {dev}")
    # C5 n = 5 spot check at alpha = -1
    ok, rows = True, []
    for R in (0.05, 0.3, 0.6, 0.9):
        res, cnt, idx, neg, spk = run2(5, 'c', -1.0, 1.0, R, 'mic', N=120)
        ok &= cnt == 0 and idx == 0
        rows.append(f"cap R={R}: {cnt}/{idx}")
    for (lab, s) in (('flat', 0), ('AdS y+=1', 1)):
        for y0 in (1.5, 4.0):
            res, cnt, idx, neg, spk = run2(5, 'b', -1.0, 1.0, y0, 'mic', N=120, s=s)
            ok &= cnt == 0 and idx == 0
            rows.append(f"BH {lab} y0={y0}: {cnt}/{idx}")
    report("C5 d = 5 at alpha = -1: microcanonical caps and black holes have no LMS-negative mode and Delta_I = 0 "
           "[numerical]", ok, "; ".join(rows))


# =============================================================================================== main


def main(argv):
    t0 = time.time()
    print(f"lms_microcanonical_caps.py  python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"scipy {__import__('scipy').__version__}  sympy {sp.__version__}  mpmath {mp.__version__}")
    mp.mp.dps = 40
    sections = [a.upper() for a in argv] or ['D', 'V', 'C']
    for s in sections:
        {'D': run_D, 'V': run_V, 'C': run_C}[s]()
    print()
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} passed, {f} failed")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.1f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
