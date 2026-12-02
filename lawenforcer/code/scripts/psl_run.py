"""psl_run.py -- controls K1-K4 and tests T-A..T-G of the frozen protocol
RESULTS_2026-10-25_partner_slope_lemma.md: the partner-slope lemma on the corpus's 40-coordinate general seed, for any
spectral function g, and its extension to added Clebsch-weighted fermion sectors (cone and linear arenas).

Model: scripts/psl_model.py (verbatim copy of phh_run.py l.52-255) plus the 32 x 32 Dirac operator of
vacuum_general_seed.py general_D (one family): D = [[A, TMT^T], [(TMT^T)^dag, conj(A)]], A = L B T^T + T B^dag L^T.
V_g = Tr g(D^2) over the 32 eigenvalues; added sectors t * Tr g(D_B^2) with M_B = y_B (H - c P6(H)), F = 0.
"""
import sys, pathlib, traceback
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import psl_common as pc
import numpy as np
from psl_model import (Bof, composite, unpack, pack, Model, line_poly, grad_hess, gen_eig, eye40, XIDX, ALL,
                       SHAPE_IDX, gauge_vectors, aligned_point, CCVS_Y, xcoord, su_basis)

pc.startup(__file__)
say = pc.say
REC = {'controls': {}, 'tests': {}, 'recorded': {}, 'deviations': []}
STATUS = {}


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100)
            say(name)
            say('=' * 100)
            try:
                ok = fn()
                STATUS[name] = 'PASS' if ok else 'FAIL'
            except Exception:
                traceback.print_exc(file=sys.stdout)
                STATUS[name] = 'INCONCLUSIVE'
            say('-> %s: %s' % (name, STATUS[name]))
        return run
    return deco


def fmt(a):
    return ' '.join('%.6g' % v for v in a)


# =====================================================================================================================
# Dirac operator, P6, spectral functionals
# =====================================================================================================================
Lm = np.zeros((16, 8)); Tm = np.zeros((16, 8))
for _i in range(4):
    for _a in range(2):
        Lm[4 * _i + _a, 2 * _i + _a] = 1
        Tm[4 * _i + 2 + _a, 2 * _i + _a] = 1
Z8 = np.zeros((8, 8), complex)


def Dof(B, M):
    A = Lm @ B @ Tm.T + Tm @ B.conj().T @ Lm.T
    Mh = Tm @ M @ Tm.T
    return np.block([[A, Mh], [Mh.conj().T, A.conj()]])


def P6(H):
    H4 = H.reshape(4, 2, 4, 2)
    A = 0.25 * (H4 - H4.transpose(2, 1, 0, 3) - H4.transpose(0, 3, 2, 1) + H4.transpose(2, 3, 0, 1))
    return A.reshape(8, 8)


class Trunc:
    def __init__(self, c2, c4):
        self.c2, self.c4 = c2, c4
        self.name = 'trunc(c2=%g,c4=%g)' % (c2, c4)

    def g(self, x):
        return self.c4 * x * x - self.c2 * x

    def gp(self, x):
        return 2 * self.c4 * x - self.c2


class ExpCut:
    """f(u) = e^{-u}(p - p'), G_f = e^{-x} p, F_f = e^{-x}(p + p' + p'' + p'''); g = F_f, g' = -e^{-x} p."""
    def __init__(self, pcoef):
        self.p = np.polynomial.Polynomial(pcoef)
        P = self.p.copy()
        d = self.p
        for _ in range(4):
            d = d.deriv(1)
            P = P + d
        self.P = P
        self.phi0 = float(self.p(0) - self.p.deriv(1)(0))
        self.phi2 = float(self.p(0))
        self.name = 'exp p=%s' % list(pcoef)

    def g(self, x):
        return np.exp(-x) * self.P(x)

    def gp(self, x):
        return -np.exp(-x) * self.p(x)

    def f(self, x):
        return np.exp(-x) * (self.p(x) - self.p.deriv(1)(x))


def trg(gobj, B, M):
    lam = np.linalg.eigvalsh(Dof(B, M))
    return float(np.sum(gobj.g(lam * lam)))


def Vfull(gobj, y, sectors=(), half=False):
    """V(q) = s*Tr g(D^2) + sum_t s*t*Tr g(D_B^2); s = 1/2 if half."""
    Y = [np.array([[v]], complex) for v in y]
    s = 0.5 if half else 1.0

    def V(q):
        F, S, X = unpack(q)
        H = composite(X)
        v = s * trg(gobj, Bof(F, S, Y), H)
        for (t, yB, c) in sectors:
            v += s * t * trg(gobj, Z8, yB * (H - c * P6(H)))
        return v
    return V


def Vlin(gobj, sectors=(), half=False):
    s = 0.5 if half else 1.0

    def V(H):
        v = s * trg(gobj, Z8, H)
        for (t, yB, c) in sectors:
            v += s * t * trg(gobj, Z8, yB * (H - c * P6(H)))
        return v
    return V


def hess_fd(f, q, dirs, h):
    n = len(dirs)
    Hm = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            di, dj = dirs[i], dirs[j]
            v = (f(q + h * di + h * dj) - f(q + h * di - h * dj) - f(q - h * di + h * dj) + f(q - h * di - h * dj)) / (4 * h * h)
            Hm[i, j] = Hm[j, i] = v
    return Hm


def hess_rich(f, q, dirs, h=2e-3):
    return (4 * hess_fd(f, q, dirs, h / 2) - hess_fd(f, q, dirs, h)) / 3


def grad_fd(f, q, dirs, h=1e-3):
    g1 = np.array([(f(q + h * d) - f(q - h * d)) / (2 * h) for d in dirs])
    h2 = h / 2
    g2 = np.array([(f(q + h2 * d) - f(q - h2 * d)) / (2 * h2) for d in dirs])
    return (4 * g2 - g1) / 3


def d2_line(f, q, d, h=2e-3):
    a = (f(q + h * d) + f(q - h * d) - 2 * f(q)) / h ** 2
    h2 = h / 2
    b = (f(q + h2 * d) + f(q - h2 * d) - 2 * f(q)) / h2 ** 2
    return (4 * b - a) / 3


def radial_minima(gobj, sectors, rgrid=np.linspace(0.02, 3.0, 3001)):
    """Zeros of h(r) = g'(r^4) + sum t yB^2 g'(yB^2 r^4) going - to + (radial minima); returns sorted by V."""
    def hfun(r):
        v = gobj.gp(r ** 4)
        for (t, yB, c) in sectors:
            v += t * yB ** 2 * gobj.gp(yB ** 2 * r ** 4)
        return v
    hv = np.array([hfun(r) for r in rgrid])
    out = []
    for k in range(len(rgrid) - 1):
        if hv[k] < 0 <= hv[k + 1]:
            a, b = rgrid[k], rgrid[k + 1]
            for _ in range(200):
                m = 0.5 * (a + b)
                if hfun(m) < 0:
                    a = m
                else:
                    b = m
            out.append(0.5 * (a + b))
    return out, hfun


def xq(r, extra=None):
    X = np.zeros((4, 2), complex); X[3, 0] = r
    if extra is not None:
        X = X + extra
    return pack(np.zeros((2, 2), complex), np.zeros((4, 4), complex), X)


E40 = np.eye(40)
XDIRS = [E40[i] for i in XIDX]
MODEL0 = Model(CCVS_Y, 2.0, 1.0)


def xblock_eigs(V, q, h=2e-3):
    Hm = hess_rich(V, q, XDIRS, h)
    G = MODEL0.metric(q, XDIRS)
    lam, nnull, _ = gen_eig(Hm, G)
    return lam, Hm, G


rng = np.random.default_rng(20251025)
CUTS_A = [(1, -1.5), (1, -3, 1), (-1, 3, -1), (2, -5, 1)]
P_E = (0.118, -0.971, 3.975, -1.238)


# =====================================================================================================================
# CONTROLS
# =====================================================================================================================
@guarded('K1 trace identities A3_general_trace2/4 for the 32 x 32 D')
def K1():
    ok = True
    for k in range(3):
        F = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        S = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); S = S + S.conj().T
        X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        y = rng.uniform(0.3, 2.0, size=4)
        Y = [np.array([[v]], complex) for v in y]
        B = Bof(F, S, Y); H = composite(X); D = Dof(B, H)
        K = B.conj().T @ B; HH = H @ H.conj().T
        t2 = np.trace(D @ D).real; t4 = np.trace(D @ D @ D @ D).real
        p2 = 4 * np.trace(K).real + 2 * np.sum(np.abs(H) ** 2)
        p4 = 4 * np.trace(K @ K).real + 8 * np.trace(K @ HH).real + 2 * np.trace(HH @ HH).real
        e2, e4 = abs(t2 - p2) / abs(p2), abs(t4 - p4) / abs(p4)
        ok &= check('sample %d: Tr D^2, Tr D^4 match' % k, e2 < 1e-10 and e4 < 1e-10 and np.allclose(D, D.conj().T),
                    'rel err %.1e, %.1e' % (e2, e4))
    return ok


@guarded('K2 V_g with the truncation g equals PHH Model.V')
def K2():
    ok = True
    for k in range(3):
        y = tuple(rng.uniform(0.3, 2.0, size=4)); c2, c4 = rng.uniform(0.5, 3), rng.uniform(0.5, 2)
        q = rng.normal(size=40) * 0.7
        a = Vfull(Trunc(c2, c4), y)(q); b = Model(y, c2, c4).V(q)
        ok &= check('sample %d' % k, abs(a - b) <= 1e-10 * max(1, abs(b)), 'V_g %.12g  PHH %.12g' % (a, b))
    return ok


@guarded('K3 PHH H1 certified 40-dimensional spectrum at the CCvS point, through V_g')
def K3():
    q = aligned_point(0.5, 2.0, 1.0)
    V = Vfull(Trunc(2.0, 1.0), CCVS_Y)
    g, Hm = grad_hess(V, q, eye40(ALL))
    G = MODEL0.metric(q, eye40(ALL))
    lam, nnull, _ = gen_eig(Hm, G)
    target = np.sort(np.array([-2.0] * 1 + [0.0] * 18 + [5.0] * 6 + [8.0] * 10))
    REC['controls']['K3_spectrum'] = lam
    ok = check('stationary in 40 directions', np.max(np.abs(g)) < 1e-8, 'max|grad| %.1e' % np.max(np.abs(g)))
    ok &= check('range of G is 35-dimensional', len(lam) == 35, 'dim %d' % len(lam))
    ok &= check('spectrum {-2:1, 0:18, 5:6, 8:10}', len(lam) == 35 and np.max(np.abs(lam - target)) < 1e-6,
                'max dev %.1e' % (np.max(np.abs(lam - target)) if len(lam) == 35 else np.nan))
    return ok


@guarded('K4 P6 projector; P6(H0) = 0; PS gauge vectors null at the two-sector point of claim E')
def K4():
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); H = composite(X)
    ok = check('P6^2 = P6', np.max(np.abs(P6(P6(H)) - P6(H))) < 1e-14)
    ok &= check('P6(composite(r e3 e0)) = 0', np.max(np.abs(P6(composite(unpack(xq(1.0))[2])))) == 0)
    g = ExpCut(P_E); sec = [(1.0, 1.5, 3.0)]
    rs, _ = radial_minima(g, sec)
    V = Vfull(g, CCVS_Y, sec, half=True)
    q = xq(min(rs, key=lambda r: V(xq(r))))
    lam, Hm, G = xblock_eigs(V, q)
    scale = np.max(np.abs(lam))
    vecs = gauge_vectors(q)[:, 24:40]
    worst = 0.0
    for v in vecs:
        n2 = v @ G @ v
        if n2 > 1e-12:
            worst = max(worst, abs(v @ Hm @ v) / n2 / scale)
    ok &= check('gauge vectors null (relative to max|eig|)', worst < 1e-5, 'worst %.1e' % worst)
    return ok


# =====================================================================================================================
# TESTS
# =====================================================================================================================
@guarded('T-A exact shape line and six shape eigenvalues 2g\'(0), single sector, cone (claim A)')
def TA():
    ok = True
    rows = []
    for pcf in CUTS_A:
        g = ExpCut(pcf)
        roots = sorted(r.real for r in g.p.roots() if abs(r.imag) < 1e-12 and r.real > 0)
        for mstar in roots:
            r = mstar ** 0.25
            V = Vfull(g, CCVS_Y)
            q0 = xq(r)
            for j in range(3):
                for ph in (1.0, 1j):
                    for x in (0.1, 0.37, 0.8):
                        e = np.zeros((4, 2), complex); e[j, 1] = ph * x
                        lhs = V(xq(r, e)) - V(q0)
                        rhs = 2 * (2 * g.g(r * r * x * x) + g.g(x ** 4) - 3 * g.g(0.0))
                        ok &= abs(lhs - rhs) <= 1e-10 * max(1, abs(rhs))
            lam, _, _ = xblock_eigs(V, q0)
            sub = [XIDX.index(i) for i in SHAPE_IDX]
            Hs = hess_rich(V, q0, [E40[i] for i in SHAPE_IDX])
            Gs = MODEL0.metric(q0, [E40[i] for i in SHAPE_IDX])
            ls, _, _ = gen_eig(Hs, Gs)
            pred = 2 * g.gp(0.0)
            good = np.max(np.abs(ls - pred)) <= 1e-6 * max(1, abs(pred))
            ok &= check('%s m*=%.6f r=%.6f: six shape eigenvalues = 2g\'(0) = %.6f' % (g.name, mstar, r, pred), good,
                        'eigs %s' % fmt(ls))
            rows.append({'p': pcf, 'mstar': mstar, 'shape': ls, 'pred': pred, 'xblock': lam,
                         'radial_f(m*)': g.f(mstar)})
    REC['tests']['T-A'] = rows
    say('  line identity checked at x = 0.1, 0.37, 0.8 for all six shape lines and every point: %s' % ok)
    return ok


@guarded('T-B shape eigenvalues = -2 phi2 (claim B)')
def TB():
    ok = True
    for row in REC['tests'].get('T-A', []):
        phi2 = ExpCut(row['p']).phi2
        ok &= check('p=%s m*=%.4f: -2 phi2 = %.6f' % (list(row['p']), row['mstar'], -2 * phi2),
                    np.max(np.abs(row['shape'] + 2 * phi2)) <= 1e-6 * max(1, abs(phi2)))
    return ok and bool(REC['tests'].get('T-A'))


@guarded('T-C single Clebsch sector: d2V/dx2 = g\'(0) r^2 (c-2)^2 (claim C)')
def TC():
    ok = True
    d = E40[SHAPE_IDX[0]]
    for c, lit in ((0, -8), (1, -2), (1.5, -0.5), (2.5, -0.5), (3, -2), (-1, -18), (5, -18)):
        g = Trunc(2.0, 1.0)
        V = lambda q, c=c: 0.5 * trg(g, Z8, (lambda H: H - c * P6(H))(composite(unpack(q)[2])))
        _, Q = line_poly(V, xq(1.0), d)
        ok &= check('trunc c=%g: %.6f (SA list %g)' % (c, Q, lit), abs(Q - lit) <= 1e-6 * max(1, abs(lit)))
    g = ExpCut((1, -1.5)); r = (2 / 3) ** 0.25
    for c in (0, 1, 3, 5):
        V = lambda q, c=c: 0.5 * trg(g, Z8, (lambda H: H - c * P6(H))(composite(unpack(q)[2])))
        Q = d2_line(V, xq(r), d)
        pred = g.gp(0.0) * r * r * (c - 2) ** 2
        ok &= check('exp p=(1,-1.5) c=%g: %.8f, pred %.8f' % (c, Q, pred), abs(Q - pred) <= 1e-6 * max(1, abs(pred)))
    return ok


@guarded('T-D two sectors: d2V/dx2 = 2r^2{2g\'(0)[1 + t yB^2 (1-c/2)^2] + (c^2/2) t yB^2 g\'(yB^2 r^4)} (claim D)')
def TD():
    ok = True
    d = E40[SHAPE_IDX[0]]
    cases = [(Trunc(2.0, 1.0), (1.0, 1.0, 3.0)), (Trunc(2.0, 1.0), (1.0, 3.0, 3.0)), (Trunc(2.0, 1.0), (0.005, 10.0, 3.0)),
             (ExpCut(P_E), (1.0, 1.5, 3.0)), (ExpCut(P_E), (1.0, 2.0, 4.0))]
    rows = []
    for g, (t, yB, c) in cases:
        sec = [(t, yB, c)]
        rs, hfun = radial_minima(g, sec)
        V = Vfull(g, CCVS_Y, sec, half=True)
        r = min(rs, key=lambda rr: V(xq(rr)))
        Q = d2_line(V, xq(r), d)
        pred = 2 * r * r * (2 * g.gp(0.0) * (1 + t * yB ** 2 * (1 - c / 2) ** 2) + (c * c / 2) * t * yB ** 2 * g.gp(yB ** 2 * r ** 4))
        good = abs(Q - pred) <= 1e-4 * max(1, abs(pred))
        ok &= check('%s t=%g yB=%g c=%g r=%.6f: %.6f, pred %.6f (sign %s)' % (g.name, t, yB, c, r, Q, pred,
                    '+' if pred > 0 else '-'), good)
        rows.append({'g': g.name, 't': t, 'yB': yB, 'c': c, 'r': r, 'd2': Q, 'pred': pred})
    # truncation criterion: max over c of S/c2 = -2 + 2uq/(u-q), q = u(yB^2-1)/(1+u yB^2); positive iff yB^2 (1-t) > 2
    bad = 0; npts = 0
    for t in (0.002, 0.01, 0.1, 0.5, 1, 2, 5):
        for yB in np.linspace(0.1, 20, 200):
            u = t * yB ** 2
            q = u * (yB ** 2 - 1) / (1 + u * yB ** 2)
            cs = np.linspace(-60, 60, 24001)
            S = -2 - 2 * u * (1 - cs / 2) ** 2 + (cs ** 2 / 2) * q
            smax = S.max()
            crit = yB ** 2 * (1 - t) > 2
            npts += 1
            if abs(yB ** 2 * (1 - t) - 2) > 0.05 and ((smax > 1e-9) != crit):
                bad += 1
    ok &= check('truncation criterion (flip iff yB^2(1-t) > 2) on %d grid points' % npts, bad == 0, 'mismatches %d' % bad)
    REC['tests']['T-D'] = rows
    return ok


E_RESULT = {}


@guarded('T-E counterexample on the cone: f0 > 0, f2 > 0, t = 1, yB = 1.5, c = 3 (claim E)')
def TE():
    g = ExpCut(P_E); sec = [(1.0, 1.5, 3.0)]
    say('  phi0 = f(0) = %.6f, phi2 = %.6f' % (g.phi0, g.phi2))
    rs, hfun = radial_minima(g, sec)
    V = Vfull(g, CCVS_Y, sec, half=True)
    r = min(rs, key=lambda rr: V(xq(rr)))
    q = xq(r)
    lam, Hm, G = xblock_eigs(V, q)
    scale = np.max(np.abs(lam))
    nz = int(np.sum(np.abs(lam) < 1e-5 * scale)); npos = int(np.sum(lam >= 1e-5 * scale)); nneg = int(np.sum(lam <= -1e-5 * scale))
    gr = grad_fd(V, q, XDIRS)
    say('  radial minima r = %s; chosen r = %.8f, V = %.8f, max|grad_X| = %.1e' % (fmt(rs), r, V(q), np.max(np.abs(gr))))
    say('  X-block eigenvalues: %s' % fmt(lam))
    E_RESULT.update(r=r, lam=lam)
    REC['tests']['T-E'] = {'r': r, 'phi0': g.phi0, 'phi2': g.phi2, 'eigs': lam, 'zeros': nz, 'pos': npos, 'neg': nneg}
    ok = check('phi0 > 0 and phi2 > 0', g.phi0 > 0 and g.phi2 > 0)
    ok &= check('stationary in the X block', np.max(np.abs(gr)) < 1e-7)
    ok &= check('exactly 9 zeros, 7 positive, 0 negative', nz == 9 and npos == 7 and nneg == 0,
                'zeros %d pos %d neg %d' % (nz, npos, nneg))
    REC['tests']['T-E_verdict'] = 'PARTNER-STABLE (cone)' if ok else 'NOT PARTNER-STABLE'
    say('  verdict: %s' % REC['tests']['T-E_verdict'])
    return ok


def sym_basis():
    out = []
    for i in range(8):
        for j in range(i, 8):
            for ph in (1.0, 1j):
                E = np.zeros((8, 8), complex)
                E[i, j] = ph; E[j, i] = ph
                out.append(E)
    return out


@guarded('T-F linear arena (72 real): single sector 56 x 2g\'(0) + 15 zeros + 1 radial; two-sector count (claim F)')
def TF():
    basis = sym_basis()
    G = 2 * np.array([[np.real(np.vdot(a, b)) for b in basis] for a in basis])
    E0 = np.zeros((8, 8), complex); E0[6, 6] = 1.0                   # (I,a) = (3,0) -> index 6

    def spec(V, s):
        H0 = s * E0
        f = lambda v: V(H0 + sum(c * b for c, b in zip(v, basis)))
        dirs = list(np.eye(72))
        Hm = hess_rich(f, np.zeros(72), dirs)
        lam, _, _ = gen_eig(Hm, G)
        return lam
    ok = True
    for g, r in ((Trunc(2.0, 1.0), 1.0), (ExpCut(P_E), None)):
        if r is None:
            rs, _ = radial_minima(g, [])
            r = min(rs, key=lambda rr: Vfull(g, CCVS_Y)(xq(rr)))
        lam = spec(Vlin(g), r * r)
        pred = 2 * g.gp(0.0); scale = np.max(np.abs(lam))
        n56 = int(np.sum(np.abs(lam - pred) <= 1e-5 * scale)); nz = int(np.sum(np.abs(lam) < 1e-5 * scale))
        ok &= check('%s r=%.6f: 56 eigenvalues at 2g\'(0)=%.6f, 15 zeros, 1 positive' % (g.name, r, pred),
                    n56 == 56 and nz == 15 and int(np.sum(lam > 1e-5 * scale)) == 1, 'n56 %d zeros %d' % (n56, nz))
        REC['tests']['T-F_single_' + g.name] = lam
    g = ExpCut(P_E); sec = [(1.0, 1.5, 3.0)]
    r = E_RESULT.get('r')
    if r is None:
        rs, _ = radial_minima(g, sec); r = min(rs, key=lambda rr: Vfull(g, CCVS_Y, sec, half=True)(xq(rr)))
    lam = spec(Vlin(g, sec, half=True), r * r)
    scale = np.max(np.abs(lam)); nneg = int(np.sum(lam < -1e-5 * scale))
    say('  two-sector (E) linear-arena eigenvalues: %s' % fmt(lam))
    REC['tests']['T-F_two_sector'] = {'eigs': lam, 'neg': nneg}
    verdict = 'EXTENSION HOLDS (linear)' if nneg >= 40 else ('EXTENSION FAILS (linear)' if nneg == 0 else 'MIXED (%d negative)' % nneg)
    REC['tests']['T-F_verdict'] = verdict
    say('  negative eigenvalues: %d -> %s' % (nneg, verdict))
    return ok


@guarded('T-G physical hierarchy, general g: six shape eigenvalues within 10 eps^2 max(1,|2g\'(0)|) of 2g\'(0) (claim G)')
def TG():
    ok = True
    Y = [np.array([[v]], complex) for v in CCVS_Y]
    rows = []
    for g in (ExpCut((1, -1.5)), Trunc(2.0, 1.0)):
        rs, _ = radial_minima(g, [])
        r0 = rs[0]
        V = Vfull(g, CCVS_Y)
        pred = 2 * g.gp(0.0)
        for eps in (1e-1, 1e-2, 1e-3):
            for k in range(3):
                F = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                S = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); S = 0.3 * (S + S.conj().T)
                smax = np.linalg.norm(Bof(F, S, Y), 2)
                F = F * eps * r0 ** 2 / smax
                X = np.zeros((4, 2), complex); X[3, 0] = r0
                q = pack(F, S, X)
                # run 2 (deviation D1): the X block has O(eps^2) soft modes (would-be gauge directions of the condensate
                # relative to the Dirac structure). Run 1's capped Newton (60 steps, |step| <= 0.05, rcond 1e-8) stalled
                # at |grad| ~ 1e-4 for eps = 1e-3. Here: an eigen-decomposed Newton step that inverts every mode with
                # |lambda| > 1e-12 (exact zero modes skipped), the cap only while |grad| > 1e-3, up to 300 steps.
                # run 3 (deviation D2): run 2's uncapped step left the aligned branch once (eps = 1e-2, #0) and stopped
                # at |grad| ~ 2e-7 twice. Here the step is always capped at 0.05 and backtracked until |grad| decreases,
                # so the iteration stays on the branch connected to r e3 e0; up to 600 steps.
                gr = grad_fd(V, q, XDIRS)
                for it in range(600):
                    if np.max(np.abs(gr)) < 1e-10:
                        break
                    Hm = hess_rich(V, q, XDIRS)
                    w, U = np.linalg.eigh(Hm)
                    keep = np.abs(w) > 1e-12
                    step = -U[:, keep] @ ((U[:, keep].T @ gr) / w[keep])
                    n = np.linalg.norm(step)
                    if n > 0.05:
                        step *= 0.05 / n
                    tstep = 1.0
                    while True:
                        qn = q.copy(); qn[24:40] += tstep * step
                        gn = grad_fd(V, qn, XDIRS)
                        if np.linalg.norm(gn) < np.linalg.norm(gr) or tstep < 1e-4:
                            break
                        tstep *= 0.5
                    q, gr = qn, gn
                lam, _, _ = xblock_eigs(V, q)
                tol = 10 * eps ** 2 * max(1, abs(pred)) + 1e-6
                nin = int(np.sum(np.abs(lam - pred) <= tol))
                good = nin == 6 and np.max(np.abs(gr)) < 1e-7
                ok &= check('%s eps=%.0e #%d: %d eigenvalues within %.1e of %.4f' % (g.name, eps, k, nin, tol, pred), good,
                            'max|grad| %.1e; lowest %s' % (np.max(np.abs(gr)), fmt(lam[:8])))
                rows.append({'g': g.name, 'eps': eps, 'k': k, 'eigs': lam, 'n_in': nin})
    REC['tests']['T-G'] = rows
    return ok


@guarded('Recorded (not verdict-bearing): seeded scan of cubic cutoffs with f0 > 0, f2 > 0')
def SCAN():
    rs_ = np.random.default_rng(20251025)
    tried = stable = 0; examples = []
    d = E40[SHAPE_IDX[0]]
    for k in range(600):
        eps = 10 ** rs_.uniform(-2.5, 0); dl = rs_.uniform(-eps * 0.99, 2); a = rs_.uniform(0, 8); b = rs_.uniform(0, 5)
        g = ExpCut((eps, -dl, a, -b))
        if not (g.phi0 > 0 and g.phi2 > 0):
            continue
        for (yB, c) in ((1.5, 3.0), (2.0, 4.0), (1.3, 6.0)):
            sec = [(1.0, yB, c)]
            rs, _ = radial_minima(g, sec)
            if not rs:
                continue
            V = Vfull(g, CCVS_Y, sec, half=True)
            r = min(rs, key=lambda rr: V(xq(rr)))
            tried += 1
            Q = d2_line(V, xq(r), d)
            if Q > 1e-8:
                stable += 1
                if len(examples) < 5:
                    examples.append({'p': [eps, -dl, a, -b], 'yB': yB, 'c': c, 'r': r, 'd2': Q})
    say('  radial minima tried: %d; partner-stable (shape d2V > 0): %d (%.1f%%)' % (tried, stable, 100.0 * stable / max(tried, 1)))
    for e in examples:
        say('  example %s' % e)
    REC['recorded']['scan'] = {'tried': tried, 'stable': stable, 'examples': examples}
    return True


for fn in (K1, K2, K3, K4, TA, TB, TC, TD, TE, TF, TG, SCAN):
    fn()

say('\n' + '=' * 100)
say('SUMMARY')
say('=' * 100)
for k, v in STATUS.items():
    say('  %-100s %s' % (k[:100], v))
ctrl_ok = all(v == 'PASS' for k, v in STATUS.items() if k.startswith('K'))
lemma = all(STATUS.get(k) == 'PASS' for k in STATUS if k.startswith(('T-A', 'T-B', 'T-C')))
REC['verdict'] = {
    'controls': 'PASS' if ctrl_ok else 'FAIL',
    'lemma_single_line': ('LEMMA EXACT (single eigenvalue line)' if lemma else 'NOT ESTABLISHED') if ctrl_ok else 'VOID (controls)',
    'extension_cone': REC['tests'].get('T-E_verdict', 'INCONCLUSIVE') if ctrl_ok else 'VOID (controls)',
    'extension_linear': REC['tests'].get('T-F_verdict', 'INCONCLUSIVE') if ctrl_ok else 'VOID (controls)',
    'status': dict(STATUS)}
say('VERDICT', REC['verdict'])
pc.save_json('psl_run.json', REC)
