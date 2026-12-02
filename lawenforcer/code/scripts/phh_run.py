"""phh_run.py -- controls K1-K4 and tests H1-H3 of the frozen protocol
RESULTS_2026-09-27_physical_hierarchy_hessian.md: the Majorana (Delta) Hessian of the spectral potential on the
corpus's general-seed fluctuation space (F, S, X; 40 real coordinates, one family) at the CCvS point and at the
physical hierarchy.

Model (numpy re-implementation of scripts/vacuum_general_seed.py; tied to its certified numbers by K1-K3):
  B = kron(1_4, y_u F + y_d Ft) + kron(S, (y_nu - y_u) F + (y_e - y_d) Ft),  Ft = -QB2 conj(F) QB2
  H = composite(X),  H[i, j] = X[j//2, i%2] * X[i//2, j%2]
  Tr D^2 = 4 tr K + 2 |H|^2,  Tr D^4 = 4 tr K^2 + 8 tr(K HH) + 2 tr(HH^2),  K = B^dag B, HH = H H^dag
  V = c4 Tr D^4 - c2 Tr D^2 + delta * 4 tr K;  metric G(dq, dq) = 4 |dB|^2 + 2 |dH|^2
Derivatives: exact, by degree-8 polynomial fits along lines (rule 4).
"""
import sys, pathlib, itertools, traceback
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phh_common as pc
import numpy as np

pc.startup(__file__)
say = pc.say
REC = {'controls': {}, 'tests': {}, 'recorded': {}, 'deviations': []}
STATUS = {}
TOLZ = 1e-6      # relative (times c2) zero threshold
FLOOR = 1e-9     # numerical floor (times c2)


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


# =====================================================================================================================
# model
# =====================================================================================================================
QB = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex),
      np.array([[0, 1j], [1j, 0]], complex)]
QB2 = QB[2]
Pu = np.array([[1, 0], [0, 0]], complex)
Pd = np.array([[0, 0], [0, 1]], complex)


def tilde(F):
    return -QB2 @ F.conj() @ QB2


def Bof(F, S, Y):
    Yu, Yd, Yn, Ye = Y
    return (np.kron(np.eye(4), np.kron(F, Yu) + np.kron(tilde(F), Yd))
            + np.kron(S, np.kron(F, Yn - Yu) + np.kron(tilde(F), Ye - Yd)))


def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def traces(B, H):
    K = B.conj().T @ B
    HH = H @ H.conj().T
    tr2 = 4 * np.trace(K).real + 2 * np.sum(np.abs(H) ** 2)
    tr4 = 4 * np.trace(K @ K).real + 8 * np.trace(K @ HH).real + 2 * np.trace(HH @ HH).real
    return tr2, tr4, np.trace(K).real


# coordinates q in R^40: F (8) | S (16: 4 diagonal, then (i<j) real, imag) | X (16)
IF, IS, IX = slice(0, 8), slice(8, 24), slice(24, 40)
SPAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def unpack(q):
    f = q[IF]
    F = np.array([[f[0] + 1j * f[1], f[2] + 1j * f[3]], [f[4] + 1j * f[5], f[6] + 1j * f[7]]])
    s = q[IS]
    S = np.diag(s[:4]).astype(complex)
    for k, (i, j) in enumerate(SPAIRS):
        S[i, j] = s[4 + 2 * k] + 1j * s[5 + 2 * k]
        S[j, i] = s[4 + 2 * k] - 1j * s[5 + 2 * k]
    x = q[IX]
    X = np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
    return F, S, X


def pack(F, S, X):
    q = np.zeros(40)
    q[IF] = [F[0, 0].real, F[0, 0].imag, F[0, 1].real, F[0, 1].imag, F[1, 0].real, F[1, 0].imag,
             F[1, 1].real, F[1, 1].imag]
    s = np.zeros(16)
    s[:4] = np.real(np.diag(S))
    for k, (i, j) in enumerate(SPAIRS):
        s[4 + 2 * k] = S[i, j].real
        s[5 + 2 * k] = S[i, j].imag
    q[IS] = s
    x = np.zeros(16)
    for I in range(4):
        for a in range(2):
            x[2 * (2 * I + a)] = X[I, a].real
            x[2 * (2 * I + a) + 1] = X[I, a].imag
    q[IX] = x
    return q


class Model:
    def __init__(self, y, c2, c4, delta=0.0):
        yu, yd, yn, ye = y
        self.Y = [np.array([[yu]], complex), np.array([[yd]], complex), np.array([[yn]], complex),
                  np.array([[ye]], complex)]
        self.c2, self.c4, self.delta = c2, c4, delta

    def V(self, q):
        F, S, X = unpack(q)
        tr2, tr4, trK = traces(Bof(F, S, self.Y), composite(X))
        return self.c4 * tr4 - self.c2 * tr2 + self.delta * 4 * trK

    def dBdH(self, q, e):
        """Exact linearisation of (B, H) along coordinate vector e at q."""
        F, S, X = unpack(q)
        dF, dS, dX = unpack(e)
        dB = Bof(dF, S, self.Y) + (Bof(F, S + dS, self.Y) - Bof(F, S, self.Y))
        dH = composite(X + dX) - composite(X) - composite(dX)       # the bilinear part: dcomposite(X, dX)
        return dB, dH

    def metric(self, q, dirs):
        L = [self.dBdH(q, d) for d in dirs]
        n = len(dirs)
        G = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                g = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
                G[i, j] = G[j, i] = g
        return G


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)        # Chebyshev points on [-1, 1]


def line_poly(f, q, d, tau=0.5):
    vals = np.array([f(q + tau * t * d) for t in NODES])
    c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
    return c[1] / tau, 2 * c[2] / tau ** 2          # first derivative, second derivative along d


def grad_hess(f, q, dirs):
    n = len(dirs)
    g = np.zeros(n)
    Q = np.zeros(n)
    for i, d in enumerate(dirs):
        g[i], Q[i] = line_poly(f, q, d)
    Hm = np.diag(Q.copy())
    for i in range(n):
        for j in range(i + 1, n):
            _, Qij = line_poly(f, q, dirs[i] + dirs[j])
            Hm[i, j] = Hm[j, i] = 0.5 * (Qij - Q[i] - Q[j])
    return g, Hm


def fd_hess(f, q, dirs, h):
    n = len(dirs)
    Hm = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            di, dj = dirs[i], dirs[j]
            v = (f(q + h * di + h * dj) - f(q + h * di - h * dj) - f(q - h * di + h * dj) + f(q - h * di - h * dj)) / (4 * h * h)
            Hm[i, j] = Hm[j, i] = v
    return Hm


def gen_eig(Hm, G, tol=1e-10):
    """Generalized eigenvalues of (Hm, G) on the range of G; also returns the null-space residual of Hm."""
    w, U = np.linalg.eigh(G)
    keep = w > tol * max(w.max(), 1e-300)
    P = U[:, keep] / np.sqrt(w[keep])
    lam = np.linalg.eigvalsh(P.T @ Hm @ P)
    N = U[:, ~keep]
    null_res = float(np.max(np.abs(N.T @ Hm @ N))) if N.shape[1] else 0.0
    return np.sort(lam), int((~keep).sum()), null_res


def eye40(idx):
    E = np.eye(40)
    return [E[i] for i in idx]


XIDX = list(range(24, 40))
ALL = list(range(40))


def xcoord(I, a, part):
    return 24 + 2 * (2 * I + a) + part


SHAPE_IDX = [xcoord(j, 1, p) for j in range(3) for p in (0, 1)]


def su_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1; m[j, i] = -1; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = 1j; m[j, i] = 1j; out.append(m)
    for k in range(n - 1):
        d = np.zeros(n, complex); d[:k + 1] = 1j; d[k + 1] = -1j * (k + 1)
        out.append(np.diag(d))
    return out


def gauge_vectors(q):
    F, S, X = unpack(q)
    vecs = []
    Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    for A4 in su_basis(4):
        vecs.append(pack(Z2, A4 @ S - S @ A4, A4 @ X))
    for AL in su_basis(2):
        vecs.append(pack(AL @ F, Z4, np.zeros((4, 2), complex)))
    for AR in su_basis(2):
        vecs.append(pack(-F @ AR, Z4, X @ AR.T))
    return np.array(vecs)


def random_unitary(n, rng):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Qm, R = np.linalg.qr(M)
    Qm = Qm @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    return Qm / np.linalg.det(Qm) ** (1.0 / n)


rng = np.random.default_rng(20260927)
CCVS_Y = (2.0, 2.0, 1.0, 1.0)          # (y_u, y_d, y_nu, y_e): k_u = k_d = 2, k_nu = k_e = 1


def aligned_point(v, s, r):
    F = v * Pu
    S = np.zeros((4, 4), complex); S[3, 3] = s
    X = np.zeros((4, 2), complex); X[3, 0] = r
    return pack(F, S, X)


# =====================================================================================================================
# CONTROLS
# =====================================================================================================================
@guarded('K1 traces reproduce the certified three-family sample (vacuum_general_seed.py)')
def K1():
    F = np.array([[1, 1j], [2, 1 - 1j]])
    S = np.array([[1, 1 + 1j, 0, 0], [1 - 1j, 2, 0, 0], [0, 0, -1, 0], [0, 0, 0, 3]], complex)
    X = np.array([[1, 1j], [0, 1], [1, 0], [2, 1 - 1j]])
    Yu = np.diag([1, 2, 4]).astype(complex)
    Yd = np.array([[2, 1, 0], [0, 3, 1], [1, 0, 5]], complex)
    Yn = np.array([[1, 1j, 1], [2, 5, 0], [0, 1, 3]], complex)
    Ye = np.array([[7, 0, 1j], [1, 2, 0], [0, 0, 1]], complex)
    R = np.array([[1, 1j, 0], [1j, 2, 1], [0, 1, 3]], complex)
    B = Bof(F, S, [Yu, Yd, Yn, Ye])
    H = np.kron(composite(X), R)
    tr2, tr4, _ = traces(B, H)
    ok = check('Tr D^2 = 46368', abs(tr2 - 46368) < 1e-9 * 46368, 'Tr D^2 = %.6f' % tr2)
    ok &= check('Tr D^4 = 63195696', abs(tr4 - 63195696) < 1e-9 * 63195696, 'Tr D^4 = %.6f' % tr4)
    REC['controls']['K1'] = dict(tr2=tr2, tr4=tr4)
    return ok


@guarded('K2 universal seed reproduces the certified Hessians (correlated_vacuum_run3_output.txt)')
def K2():
    c2, c4 = 2.0, 1.0

    def Vu(p):
        phi = sum(p[k] * QB[k] for k in range(4))
        x = p[4:]
        X = np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
        tr2, tr4, _ = traces(np.kron(np.eye(4), phi), composite(X))
        return c4 * tr4 - c2 * tr2

    def Gu(p):
        n = 20
        E = np.eye(n)
        x = p[4:]
        X = np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
        L = []
        for k in range(n):
            e = E[k]
            dphi = sum(e[m] * QB[m] for m in range(4))
            xe = e[4:]
            dX = np.array([[xe[2 * (2 * I + a)] + 1j * xe[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
            L.append((np.kron(np.eye(4), dphi), composite(X + dX) - composite(X) - composite(dX)))
        G = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                G[i, j] = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
        return G
    E = np.eye(20)
    dirs = [E[k] for k in range(20)]
    out = {}
    ok = True
    for name, Xm, expect in (
            ('PS rank one', {(3, 0): 1.0}, {-3.5: 4, -4.0: 6, 0.0: 9, 8.0: 1}),
            ('equal rank two', {(3, 0): 1.0, (2, 1): 1.0}, {-2.0: 4, 0.0: 12, 8.0: 4})):
        p = np.zeros(20)
        for (I, a), val in Xm.items():
            p[4 + 2 * (2 * I + a)] = val
        g, Hm = grad_hess(Vu, p, dirs)
        lam, nnull, nres = gen_eig(Hm, Gu(p))
        vals = {}
        for l in lam:
            key = float(np.round(l, 6)) + 0.0
            vals[key] = vals.get(key, 0) + 1
        match = all(sum(1 for l in lam if abs(l - k) < 1e-6) == m for k, m in expect.items()) and len(lam) == sum(expect.values())
        ok &= check('universal seed %s: spectrum %s' % (name, expect), match and np.max(np.abs(g)) < 1e-8,
                    'got %s, |grad| %.1e' % (vals, np.max(np.abs(g))))
        out[name] = dict(spectrum=vals, grad=float(np.max(np.abs(g))))
    REC['controls']['K2'] = out
    return ok


@guarded('K3 general seed, F = 0: six shape eigenvalues = -2 c2 (corpus A2)')
def K3():
    ok = True
    for (c2, c4, y) in ((2.0, 1.0, CCVS_Y), (3.0, 0.7, (1.3, 0.6, 0.9, 1.7))):
        m = Model(y, c2, c4)
        r = (c2 / (2 * c4)) ** 0.25
        q = aligned_point(0.0, 0.3, r)
        g, Hm = grad_hess(m.V, q, eye40(XIDX))
        Gx = m.metric(q, eye40(XIDX))
        sub = [XIDX.index(i) for i in SHAPE_IDX]
        lam, _, _ = gen_eig(Hm[np.ix_(sub, sub)], Gx[np.ix_(sub, sub)])
        ok &= check('c2=%.1f c4=%.1f: shape eigenvalues = -2c2' % (c2, c4),
                    np.allclose(lam, -2 * c2, atol=FLOOR * c2 * 10) and np.max(np.abs(g)) < 1e-8,
                    'eigenvalues %s' % np.round(lam, 9))
    return ok


@guarded('K4 gauge invariance and gauge zero modes')
def K4():
    ok = True
    m = Model(CCVS_Y, 2.0, 1.0)
    q = aligned_point(0.5, 2.0, 1.0) + 0.1 * rng.normal(size=40)
    F, S, X = unpack(q)
    U4, UL, UR = random_unitary(4, rng), random_unitary(2, rng), random_unitary(2, rng)
    q2 = pack(UL @ F @ UR.conj().T, U4 @ S @ U4.conj().T, U4 @ X @ UR.T)
    ok &= check('V invariant under finite SU(4) x SU(2)_L x SU(2)_R', abs(m.V(q2) - m.V(q)) < 1e-10 * abs(m.V(q)),
                'dV = %.2e' % (m.V(q2) - m.V(q)))
    qc = aligned_point(0.5, 2.0, 1.0)
    g, Hm = grad_hess(m.V, qc, eye40(ALL))
    GV = gauge_vectors(qc)
    rank = np.linalg.matrix_rank(GV, tol=1e-9)
    res = np.max(np.abs(GV @ Hm)) / np.max(np.abs(Hm))
    ok &= check('CCvS point: gauge span has dimension 12', rank == 12, 'rank %d' % rank)
    ok &= check('CCvS point: gauge vectors are Hessian null vectors', res < 1e-6, 'max |Hv|/|H| = %.1e' % res)
    REC['controls']['K4'] = dict(gauge_rank=int(rank), null_residual=float(res))
    return ok


# =====================================================================================================================
# TESTS
# =====================================================================================================================
def xblock_analysis(m, q):
    g, Hm = grad_hess(m.V, q, eye40(XIDX))
    Gx = m.metric(q, eye40(XIDX))
    lam_all, nnull, nres = gen_eig(Hm, Gx)
    sub = [XIDX.index(i) for i in SHAPE_IDX]
    lam_shape, _, _ = gen_eig(Hm[np.ix_(sub, sub)], Gx[np.ix_(sub, sub)])
    return g, Hm, Gx, lam_all, lam_shape


@guarded('H1 CCvS control: stationarity, the shape (Delta) eigenvalues, the full spectrum')
def H1():
    c2, c4 = 2.0, 1.0
    m = Model(CCVS_Y, c2, c4)
    q = aligned_point(0.5, 2.0, 1.0)
    F, S, X = unpack(q)
    K = Bof(F, S, m.Y).conj().T @ Bof(F, S, m.Y)
    dm = np.sqrt(np.clip(np.real(np.diag(K)), 0, None))
    say('    Dirac masses on R states (colour-major: (0,u),(0,d),...,(3,u)=nu_R,(3,d)=e_R): %s' % np.round(dm, 6))
    g, Hm = grad_hess(m.V, q, eye40(ALL))
    ok = check('gradient vanishes in all 40 directions', np.max(np.abs(g)) < 1e-8, 'max |grad| = %.2e' % np.max(np.abs(g)))
    gx, Hx, Gx, lam_all, lam_shape = xblock_analysis(m, q)
    reproduced = bool(np.all(lam_shape >= -TOLZ * c2))
    ok &= check('REPRODUCED: the six shape eigenvalues are >= -1e-6 c2', reproduced, 'shape = %s' % np.round(lam_shape, 9))
    say('    expectation 0.3(c): all six exactly 0 -> max |shape| = %.2e' % np.max(np.abs(lam_shape)))
    say('    X-block (Delta, F and S fixed) spectrum: %s' % np.round(lam_all, 6))
    say('    recorded: X-block non-negative (CCvS literal claim): %s' % bool(np.all(lam_all >= -TOLZ * c2)))
    Gfull = m.metric(q, eye40(ALL))
    lam40, nnull, nres = gen_eig(Hm, Gfull)
    neg = lam40[lam40 < -TOLZ * c2]
    say('    full 40-dim generalized spectrum on range(G) (%d metric-null coordinates, Hessian residual there %.1e):' % (nnull, nres))
    say('      %s' % np.round(lam40, 6))
    say('    recorded: %d negative directions in the full spectrum: %s' % (len(neg), np.round(neg, 6)))
    # the Sigma direction that restores lepton masses: s = 2 - d
    d = np.zeros(40); d[8 + 3] = 1.0
    _, Qs = line_poly(m.V, q, d)
    Gs = m.metric(q, [d])[0, 0]
    say('    recorded: Sigma direction s = 2 - d: V\'\' = %.6f, metric = %.6f, ratio = %.6f (expected V\'\' = -4)' % (Qs, Gs, Qs / Gs))
    REC['tests']['H1'] = dict(grad=float(np.max(np.abs(g))), shape=lam_shape, xblock=lam_all, full=lam40,
                              n_negative_full=int(len(neg)), sigma_second_derivative=Qs, sigma_metric=Gs,
                              reproduced=reproduced, dirac_masses=dm)
    return ok


def newton_x(m, q, iters=400, radius=0.05):
    """Conditional stationary point in the X block: pseudo-inverse Newton with a trust region.
    (Run 1 used full steps and 25 iterations; the condensate's O(eps^2) alignment modes made it overshoot.)"""
    for it in range(iters):
        g, Hm = grad_hess(m.V, q, eye40(XIDX))
        gn = np.max(np.abs(g))
        if gn < 1e-11:
            return q, float(gn), it
        step = -np.linalg.pinv(Hm, rcond=1e-10) @ g
        nrm = np.linalg.norm(step)
        if nrm > radius:
            step *= radius / nrm
        q = q.copy()
        q[IX] += step
    g, _ = grad_hess(m.V, q, eye40(XIDX))
    return q, float(np.max(np.abs(g))), iters


@guarded('H2 physical hierarchy: six shape tachyons at -2c2 + O(eps^2)')
def H2():
    c2, c4 = 2.0, 1.0
    eps_list = [1e-1, 1e-2, 1e-3, 1e-6]
    out = {}
    saddle = True
    # (i) aligned benchmark: CCvS Yukawa pattern, s = 2, v = eps/2 (m(u_R) = 2v = eps r^2), tuned delta
    for eps in eps_list:
        v = eps / 2
        m = Model(CCVS_Y, c2, c4, delta=c2 - 8 * c4 * v * v)
        q = aligned_point(v, 2.0, 1.0)
        g, Hm = grad_hess(m.V, q, eye40(ALL))
        gx, Hx, Gx, lam_all, lam_shape = xblock_analysis(m, q)
        pred = -2 * c2 + 4 * c4 * (0.0 + (2 * v) ** 2)
        bound = 10 * eps ** 2 * c2 + FLOOR * c2
        n_cluster = int(np.sum(np.abs(lam_all + 2 * c2) <= bound))
        cond = n_cluster == 6 and np.all(np.abs(lam_shape - pred) <= FLOOR * c2 * 10)
        if eps <= 1e-2:
            saddle &= bool(cond)
        others = lam_all[(np.abs(lam_all + 2 * c2) > bound) & (lam_all < -TOLZ * c2)]
        say('  aligned eps=%.0e: |grad| %.1e; shape %s (pred %.12f); cluster count %d; other negatives %s' % (
            eps, np.max(np.abs(g)), np.round(lam_shape, 12), pred, n_cluster, np.round(others, 9)))
        out['aligned eps=%g' % eps] = dict(grad=float(np.max(np.abs(g))), shape=lam_shape, pred=pred,
                                           n_cluster=n_cluster, xblock=lam_all, other_negatives=others)
        if eps == 1e-1:
            Hfd = (4 * fd_hess(m.V, q, eye40(XIDX), 5e-4) - fd_hess(m.V, q, eye40(XIDX), 1e-3)) / 3
            rel = np.max(np.abs(Hfd - Hx)) / np.max(np.abs(Hx))
            check('FD Richardson cross-check of the X-block Hessian (eps = 0.1)', rel < 1e-6, 'max rel diff %.1e' % rel)
            out['fd_crosscheck_rel'] = float(rel)
    # (ii) random (F, S), generic Yukawas, X conditionally stationary
    ygen = (1.3, 0.7, 0.9, 1.1)
    for trial in range(3):
        F0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        S0 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); S0 = S0 + S0.conj().T
        for eps in eps_list:
            m = Model(ygen, c2, c4)
            B0 = Bof(F0, S0, m.Y)
            scale = eps / np.linalg.norm(B0, 2)          # Bof is linear in F: scale F
            q = pack(F0 * scale, S0, np.array([[0, 0], [0, 0], [0, 0], [1, 0]], complex))
            q, gres, its = newton_x(m, q)
            gx, Hx, Gx, lam_all, lam_shape_sub = xblock_analysis(m, q)
            bound = 10 * eps ** 2 * c2 + FLOOR * c2
            cluster = lam_all[np.abs(lam_all + 2 * c2) <= bound]
            others = lam_all[(np.abs(lam_all + 2 * c2) > bound) & (lam_all < -TOLZ * c2)]
            cond = len(cluster) == 6
            if eps <= 1e-2:
                saddle &= bool(cond)
            say('  random #%d eps=%.0e: Newton %d it, |grad_X| %.1e; cluster %d at %s; other negatives %s' % (
                trial, eps, its, gres, len(cluster), np.round(cluster, 9), np.round(others, 9)))
            out['random%d eps=%g' % (trial, eps)] = dict(newton_iters=its, grad=gres, cluster=cluster,
                                                         n_cluster=int(len(cluster)), other_negatives=others,
                                                         xblock=lam_all)
    ok = check('SADDLE condition: exactly six shape eigenvalues within 10 eps^2 c2 + 1e-9 c2 of -2c2 at every eps <= 1e-2',
               saddle)
    REC['tests']['H2'] = out
    REC['tests']['H2_saddle_condition'] = bool(saddle)
    return ok


@guarded('H3 crossover formula along the aligned family')
def H3():
    c2, c4 = 2.0, 1.0
    ok = True
    rows = []
    for v in (0.1, 0.3, 0.5, 0.6, 0.8):
        m = Model(CCVS_Y, c2, c4, delta=c2 - 8 * c4 * v * v)
        q = aligned_point(v, 2.0, 1.0)
        g, _ = grad_hess(m.V, q, eye40(ALL))
        _, _, _, _, lam_shape = xblock_analysis(m, q)
        pred = -2 * c2 + 4 * c4 * (0.0 + (2 * v) ** 2)
        good = np.all(np.abs(lam_shape - pred) <= 1e-6 * abs(pred) + FLOOR * c2) and np.max(np.abs(g)) < 1e-8
        ok &= bool(good)
        rows.append(dict(v=v, shape=lam_shape, pred=pred, grad=float(np.max(np.abs(g)))))
        say('    v = %.2f: shape %s, formula %.9f, |grad| %.1e' % (v, np.round(lam_shape, 9), pred, np.max(np.abs(g))))
    ok = check('shape eigenvalue = -2c2 + 4c4 (m(e_R)^2 + m(u_R)^2) at five v (crossing zero at m(u_R) = r^2)', ok)
    REC['tests']['H3'] = rows
    return ok


for part in (K1, K2, K3, K4, H1, H2, H3):
    part()

# =====================================================================================================================
say('\n' + '=' * 100)
say('VERDICT')
say('=' * 100)
for k, v in STATUS.items():
    say('  %-100s %s' % (k, v))
ctrl_ok = all(STATUS.get(k) == 'PASS' for k in STATUS if k.startswith('K'))
h1 = REC['tests'].get('H1', {}).get('reproduced')
saddle = REC['tests'].get('H2_saddle_condition')
neg_at_small = None
if 'H2' in REC['tests']:
    neg_at_small = all(v['n_cluster'] > 0 or len(v['other_negatives']) > 0
                       for k, v in REC['tests']['H2'].items() if isinstance(v, dict) and 'eps=1e-06' in k)
if not ctrl_ok:
    verdict = 'INCONCLUSIVE (a control failed)'
elif h1 is False:
    verdict = 'CCvS NOT REPRODUCED'
elif saddle:
    verdict = 'SADDLE AT THE PHYSICAL HIERARCHY'
elif neg_at_small is False:
    verdict = 'MINIMUM AT THE PHYSICAL HIERARCHY'
else:
    verdict = 'INCONCLUSIVE (no verdict condition met)'
say('\n  VERDICT: %s' % verdict)
REC['status'] = STATUS
REC['verdict'] = verdict
pc.save_json('phh_run.json', REC)
